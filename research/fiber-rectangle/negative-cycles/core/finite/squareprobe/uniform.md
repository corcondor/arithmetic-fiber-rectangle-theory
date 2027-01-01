# Uniform ordering even when the number of rows grows

**Yuta Shibahara (corcondor) × AI.** Unrefereed proof, 1 January 2027.
This strengthens the ordinary real comparison in [fixed.md](fixed.md).
No statement in this note takes a growing-depth limit of motivic periods.

## 1. Result

Use even $h\ge4$, $N=2^{h-1}+3+2t$, $t\ge0$, $N>2h$ and $n=N-2$.
Refer to (1), (5)–(10) of [fixed.md](fixed.md) for the notation. Then
there are absolute constants $C,A,n_0$ such that, whenever $n\ge n_0$,
$$
  \boxed{\displaystyle
  \sup_{0<x<1}
  \left|\frac{N^h}{2^{h+1}(h-1)!\zeta(h)}
            \frac{d(\mu_E-\mu_O)}{d\mu_*}(x)-1\right|
       \le C h^A (4/3)^h n^{-1/2}.}                              \tag{1}
$$
At the original unpadded size this tends to zero: $4/(3\sqrt2)<1$.
In particular all but **finitely many** admissible pairs $(h,N)$
have strict ordering on the whole open interval. A numerical bound
on the remaining finite set is not supplied. This does not prove
positivity for every pair. All constants below are independent of
the frozen distance $D$, including for large $D/N$.

The main difficulty is that the number of nonconstant charges is
$2^{h-1}$. An absolute estimate on the whole Taylor remainder just
after degree $h$ loses most of the parity cancellation. We first divide
out the independent logistic transforms, estimate the resulting
coefficients by the number of distinct labels, and then perform
partition inversion in the charges. Write $C$ for an absolute positive
constant that may increase from line to line.

## 2. Small coefficients on many distinct labels

Let $M(z)=\pi z/\sin(\pi z)$, $R=3/4$ and $g_z(y)=e^{zy}/M(z)-1$.
The law $\mathbb E_D$ on the $n$ remaining positions is exchangeable.
For $1\le v\le3h$ and $|z_i|\le R$, define
$$
       H_v(z_1,\ldots,z_v)=
                  \mathbb E_D\prod_{i=1}^v g_{z_i}(Y_i).
$$
We claim the analytic bounds
$$
 \boxed{\displaystyle
   |H_1|\le C/n,\qquad
   |H_v|\le(Cv)^{Cv}n^{-v/4}\quad(2\le v\le3h).}                  \tag{2}
$$
In particular any coefficient of total degree $j$ is bounded by the
corresponding right side times $R^{-j}$. Each exponent is positive.
The constants in these statements are valid as soon as $n$ exceeds
a sufficiently large absolute threshold, since $h\le1+\log_2 n$.

### One label

For the untilted law the transform is
$$
    \prod_{r=1}^{n-1}\left(1-\frac{(Nz/n)^2}{r^2}\right)^{-1}.
$$
Indeed, multiply the uniform rank average of the gap transforms by the
denominator product. With $w=Nz/n$ the numerator becomes
$n^{-1}\sum_{l=1}^n (1-w)_{l-1}(1+w)_{n-l}/((l-1)!(n-l)!)=1$
by multiplication of the two binomial series. Here $(a)_r$ is rising.
The product differs from $M(z)$ by $O(1/n)$ on the closed disk,
by the tail of $\sum r^{-2}$ and the scale $N/n=1+2/n$.
The change on tilting is $O(1/n)$ by (9) of [fixed.md](fixed.md):
one can use $\mathbb E[R_l\exp(R(1+4/(n-4))R_l)]\le C$ at uniform
rank. This proves the first bound. This sharper estimate for one
label matters in (1).

### Conditional bounds at specified ranks

Work with the independent exponentials $V_j$ and coupling (8) of
[fixed.md](fixed.md). Let $y_l=Y_{\pi(l)}$ be the tilted coordinate
at decreasing rank $l$ and
$$
      s_l=\min(l,n+1-l),\qquad
      z_l^*=\log((n+1-l)/l),\qquad b_l=(n/s_l)^R .
$$
These deterministic quantiles are denoted by $z_l^*$ only in this
section. The random vector of ordered $y_l$ is independent of the
permutation. For $p\ge1$,
$$
      \|y_l-z_l^*\|_p\le C p/\sqrt{s_l}.                          \tag{3}
$$
To verify this, write the free centered coordinate as
$\sum_j a_{lj} V_j$, with $a_{lj}=N/(nj)$ for $l\le j$ and
$-N/(n(n-j))$ otherwise. The mean differs from $z_l^*$ by
$O(1/s_l+\log(n)/n)$ by harmonic sum comparison. Also
$\sum_j a_{lj}^2\le C/s_l$. For a mean-zero sum $\sum a_j(V_j-1)$
the moment generating function is bounded by an absolute constant at
both signs of $1/(2\|a\|_2)$ by $-u-\log(1-u)\le C u^2$ on $|u|\le1/2$.
This gives the claimed moment bound for the free fluctuation. The
coupling error costs at most $Cp(1+\log n)/n$ by Minkowski and (9)
of [fixed.md](fixed.md), proving (3).

For any $v$ distinct ranks $l_i$ we also need
$$
 \mathbb E\exp\left(\frac78\sum_{i=1}^v|y_{l_i}-z_{l_i}^*|\right)
                      \le (Cv)^{Cv}.                             \tag{4}
$$
For each choice of signs bound the signed linear form by its free
centered sum, the absolute mean errors above, and
$4\sum_i R_{l_i}/(n-4)$. For each gap
$$
 \sum_i|a_{l_i j}|\le\frac{N}{n}(1+2v/n).
$$
Indeed on the shorter side of the cut the sum is at most $N/n$,
and the other side has denominator at least $n/2$. Thus every
exponential parameter after including the coupling error and factor
$7/8$ is bounded in absolute value by a constant below one for large
$n$. The sum of their squares is at most
$Cv\sum_i s_{l_i}^{-1}\le Cv(1+\log v)$ by Cauchy and distinctness.
The deterministic part of the coupling error costs only
$O(v(1+\log n)/n)$. The same logarithmic moment bound as in (3), now
on a fixed larger compact interval inside $(-1,1)$, and summation over
the $2^v$ choices give (4). These estimates give analytic domination
on a neighborhood of the required polydisk.

Put $a_i(l)=g_{z_i}(z_l^*)$ and $\delta_i(l)=g_{z_i}(y_l)-a_i(l)$.
For any fixed $j\le v$ distinct ranks of the random error factors,
(3), (4) and Hölder with exponents $7/6$ and $7$ give
$$
   \left|\mathbb E\prod_{i=1}^j\delta_i(l_i)\right|
       \le (Cv)^{Cv}\prod_{i=1}^j\frac{b_{l_i}}{\sqrt{s_{l_i}}}.
                                                                    \tag{5}
$$
In fact $|\delta_i(l)|\le C b_l |y_l-z_l^*|
\exp(R|y_l-z_l^*|)$ and $7R/6=7/8$. Apply (3) at $p=7j$.
The average of $b_l/\sqrt{s_l}$ is at most $C n^{R-1}$ since
$R+1/2>1$.

### Deterministic factors at the remaining ranks

We have $|a_i(l)|\le C b_l$ and
$$
                  \left|\sum_l a_i(l)\right|\le C n^R .           \tag{6}
$$
Indeed the integral of $g_{z_i}(\log((1-u)/u))$ on $(0,1)$ is zero
by the logistic transform. The end intervals of length $1/(n+1)$
cost $O(n^{R-1})$ and the integral of the absolute derivative on the
truncated interval is $O(n^R)$, giving (6) by the Riemann sum error.
Excluding up to $v$ ranks costs at most $Cv n^R$. For $j\ge2$,
$\sum_l b_l^j\le C n^{Rj}$ since $2R>1$.

Expand $H_v$ using $g=a+\delta$. Fix the ranks of the $\delta$ terms.
When summing the remaining $a$ terms over distinct available ranks,
apply partition inversion to their assignments. A singleton block uses
(6) after exclusions. A block of size $j\ge2$ costs at most $C^j n^{Rj}$.
The sum of the absolute inversion coefficients on $u$ elements is $u!$
by counting permutation cycles. Thus the sum on $u$ deterministic
factors costs at most $(Cv)^{Cv} n^{Ru}$, including the cancellation
of the singleton means. This sum is independent of the random errors
at the fixed ranks, since order statistics are independent of the
permutation. Sum the error factors by (5), at cost at most
$(Cv)^{Cv} n^{R(v-u)}$. Divide by $(n)_{\underline v}\ge n^v/2$
and sum the $2^v$ expansions. This proves (2).

## 3. Comparing the spectra without losing the factor $N^{-h}$

For either list $q$ use a dummy variable $t$ in
$$
   Z_q(t)=\mathbb E_D e^{t\,q\cdot Y/N}
       =B_q(t) A_q(t),\qquad
   B_q(t)=\prod_i M(t q_i/N),\qquad
   A_q(t)=\mathbb E_D\prod_i(1+g_{t q_i/N}(Y_i)).
$$
By reflection $Z_q(1)$ is the desired density. In this section all
series are truncated modulo $t^{3h+1}$ and $\|\cdot\|$ denotes the sum
of absolute coefficients through $3h$. It is submultiplicative.
Write $\Delta=E-O$, $P_j=\sum_i q_i^j$, and set
$$
       H=2^h h! N^{-h},\qquad B_*=\frac{2\zeta(h)}{h}H .
$$
Equation (10) of [fixed.md](fixed.md) gives
$$
 \begin{split}
  &P_1=0,\qquad |P_j|\le n h^j\quad(j\ge2),\\
  &\Delta P_j=0\quad(j<h),\qquad
        |\Delta P_j|/N^j\le H(3h^2/N)^{j-h}\quad(h\le j\le3h).
 \end{split}                                                       \tag{7}
$$
For the last estimate use $[z^a](\sinh z/z)^h\le h^a/a!$ and
$j!/h!\le(3h)^{j-h}$.

The logarithm of $B_q$ is $\sum_{j\ge2,\ j\ {\rm even}}
(2\zeta(j)/j) P_j t^j/N^j$. Hence
$$
  \|B_q-1\|\le C h^2/n,\qquad
  \|\Delta B-B_* t^h\|\le C B_* h^2/n.                            \tag{8}
$$
For example the logarithmic difference has leading term $B_*t^h$,
its remaining norm is bounded by $C B_* h^2/n$ by (7), and
exponentiation preserves the estimate.

For $v$ selected coordinates and $a_i\ge1$ of sum $j\le3h$, the term
in $A_q$ is
$$
   \frac{[z^a]H_v(z)}{v! N^j}\,t^j
               \sum_{i_1,\ldots,i_v\ {\rm distinct}}\prod_l q_{i_l}^{a_l}.
                                                                    \tag{9}
$$
By inversion this last sum uses products of $P_{a(B)}$ over blocks
$B$ of partitions of $[v]$, with $a(B)=\sum_{l\in B} a_l$. The absolute
coefficients sum to $v!$, canceling the factorial bound. Each nonzero
factor has degree at least two. Before differencing, each product
after division by $N^j$ is thus bounded by $(h/\sqrt n)^j$.
There are $\binom{j-1}{v-1}\le(3h)^v$ compositions. With
$U_1=C/n$ and $U_v=(Cv)^{Cv}n^{-v/4}$ for $v\ge2$, we have
$$
      \sum_{v=1}^{3h} (3h)^v v U_v\le C h^A n^{-1/2}.              \tag{10}
$$
Indeed the terms from $v=2$ onward are bounded by a geometric series
with ratio $C h^{C} n^{-1/4}$ which is below $1/2$ for large $n$.
This, (2) and (9) yield $\|A_q-1\|\le C h^A n^{-1/2}$.

In the **difference** of (9), telescope each product over its blocks.
One distinguished factor has degree $b\ge h$, costing after division
by $N^b$ at most $H(3h^2/N)^{b-h}$. All remaining factors together
cost at most $(h/\sqrt n)^{j-b}$. Thus the difference costs at most
$vH(3h^2/\sqrt n)^{j-h}$, before the coefficient and inversion bounds.
Summing over $j\ge h$ with $R^{-j}$ from (2) gives
$$
       \|\Delta A\|\le C H R^{-h}h^A n^{-1/2}.
$$
This is where the power of $n$ for **each** additional distinct
label is needed. Combining it with (8) in
$\Delta Z=(\Delta B)A_E+B_O\Delta A$ gives
$$
       \|\Delta Z-B_* t^h\|\le C B_* h^A R^{-h} n^{-1/2}            \tag{11}
$$
after increasing $A$.

## 4. The untruncated tail

Set $S=q\cdot Y$, $L=3h+1$. By (8) of [fixed.md](fixed.md),
$$
  |S|/N\le \frac{2h}{n(1-4/n)}\sum_{j=1}^{n-1} V_j,\qquad
        \mathbb E_D e^{2|S|/N}\le e^{Ch}.
$$
For the polynomial part of the error one needs the cancellation of
the randomly assigned charges. Given the ordered coordinates, reveal
the uniform assignment one at a time. The martingale of the conditional
mean of $S$ starts at zero. Two choices for the next label are paired
by a transposition, changing the sum by at most $4h\max_l|y_l|$.
Each increment therefore has absolute value at most this bound.
For completeness, conditional centering and convexity bound the
exponential moment of an increment of size at most $b$ by
$\cosh(tb)\le\exp(t^2b^2/2)$. Iteration, optimization of the exponential
tail and integration give the conditional $p$-norm at most
$C h\sqrt{pn}\max_l|y_l|$ for $p\ge2$.

The uniform individual exponential moment after (9) of
[fixed.md](fixed.md), a union bound, and integration give
$\|\max_l|y_l|\|_p\le C(p+\log n)$. Thus Cauchy–Schwarz and
$L!\ge(L/e)^L$ bound the omitted absolute Taylor tail at $t=1$ by
$$
        \frac{\|S/N\|_{2L}^L}{L!}
                   (\mathbb E_D e^{2|S|/N})^{1/2}
          \le \left(\frac{C\sqrt h\,(h+\log n)}{\sqrt n}\right)^L .
$$
This is $O(B_*/n)$ uniformly: $B_*\ge n^{-h}$ for large $n$,
$h\le1+\log_2 n$, and the displayed parenthesis is at most
$n^{-9/20}$ for sufficiently large $n$. Indeed
$9(3h+1)/20\ge h+1$ for $h\ge4$.
Combining with (11) proves (1).

## 5. Scope

In particular the original increasing-row family, with **no added
padding**, eventually has positive differences of measures even on
sets approaching $x=1$. For the padded families the statement is uniform
in the same direction. This proof is analytic and uses elementary bounds
on normalized gap moments. It neither estimates a motivic projection
from the real asymptotics nor supplies a common sign for the integers
$L_m$. The large absolute threshold in (1) has not been optimized.

## 6. Parity on a subset of rows

Let $b$ be even, $2\le b\le h$, and impose the parity of the signs on
just these $b$ rows, with all signs on the other $h-b$ rows free.
Both lists have $2^{h-1}$ entries and are symmetric, of mean zero. Use
$E,O$ for the even and odd lists after spin multiplication, so that
the difference of their exponential sums is
$2^h(\sinh z)^b(\cosh z)^{h-b}$. Then (1) holds with main term
$2^{h+1}(b-1)!\zeta(b)N^{-b}$ and relative error bounded by
$C h^A (4/3)^b n^{-1/2}$, simultaneously in $b$.

Here are the changes in the proof. In (7) the threshold is $b$ and
$H=2^h b! N^{-b}$. Bound the coefficient of $z^a$ in
$(\sinh z/z)^b(\cosh z)^{h-b}$ by $h^a/a!$. Use $B_*=2\zeta(b)H/b$
and $t^b$ in (8) and (11), keeping the truncation at $3h$ and every
bound on the number of labels unchanged. In a telescoped product, a
distinguished block of degree $u\ge b$ costs
$H(3h^2/N)^{u-b}$. Thus the coefficient sum in the difference costs
$R^{-b}$ in place of $R^{-h}$. The bound on the tail remains valid
as $B_*\ge n^{-h}$. The fixed-row relative error $O_h(1/N)$ follows
also by the proof of [fixed.md, §3](fixed.md) applied at degree $b$.
See [complement.md](complement.md) for the corresponding physical
experiments, in which the parity switch depends on the spin.

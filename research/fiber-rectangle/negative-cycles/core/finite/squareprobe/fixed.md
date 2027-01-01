# The two original one-pair measures, ordered uniformly in distance

**Yuta Shibahara (corcondor) × AI.** Unrefereed proof, 1 January 2027.
This addresses Shibahara's proposed link from the positive measure
in [Odd forests, Theorem 4](../hamming/Odd_forests_and_brackets.pdf#page=7)
to the single-bracket projection. No random masks, auxiliary couplings,
or changes to the two parity blocks occur in this construction.

## 1. Statements

Take even $h=2d\ge4$, $N=2^{h-1}+3+2t$, $t\ge0$, $N>2h$.
Use the original columns of parity $\eta$, the all-negative column,
$t$ opposite constant pairs, and **one** variable antipodal pair.
At $t=0$ these are exactly the original measures. Write $\Gamma$
for the tunnelling coefficient divided by $A_N$, and $\Gamma_\eta^0$
for the same ratio with this last pair replaced by opposite constant
columns, at the **same** $N$.

For balanced spins $s$, the background charges are obtained by summing
the signs of all vectors of parity $\eta(-1)^d$, then appending zeros.
We write $E$ for $\eta=(-1)^d$, when the number of negative signs
**after** multiplying by $s$ is even, and $O$ for the other table.
Use $x=\tanh^2(D/N)$, $D=|X_+-X_-|$, and
$$
  \int p\,d\mu_i=\mathbb E\left[
       e^{-\sum q_j^{(i)}X_j/N}\cosh^h(D/N)\,p(x)\right],
  \qquad i=E,O .                                                 \tag{1}
$$
Only the background appears in the sum. Let $\mu_*$ denote the common
reference in (1) with all $q_j=0$. It need not be realized by a parity
block. Set $\rho=\mu_E-\mu_O$. In particular $\rho=\mu_- -\mu_+$
at $h=4m+2$. These measures have densities relative to the law of $x$.

**Theorem A (exact finite identity and uniform comparison).**
$$
   \boxed{\displaystyle \int(1-x)^d\,d\rho=\Gamma_E^0-\Gamma_O^0.} \tag{2}
$$
There are versions of the densities for which, uniformly in $0<x<1$,
$$
  \boxed{\displaystyle
    \frac{N^h}{2^{h+1}(h-1)!\,\zeta(h)}
        \frac{d\rho}{d\mu_*}(x)=1+O_h(N^{-1}) .}                  \tag{3}
$$
The same holds with $\mu_E$ or $\mu_O$ in the denominator. Thus for
each fixed $h$ and sufficiently large admissible $N$ the actual
difference is a **positive measure with full support**. Every nonzero
polynomial square, also with any positive power of $x$ or $1-x$
as an extra factor, has strictly positive integral. This holds even
on arbitrarily small open intervals. For an extension **uniform in the
row count**, see [uniform.md](uniform.md). The proof of (3) below
does not use that extension.

**Theorem B (projection).** Now $h=4m+2$, $k=m+1$, $m\ge2$.
Use the prescribed motivic expansion and spin test $\mathscr D_m$ of
[spin.md](spin.md). It takes the coefficient of $N^{-(h+m)}$, then
pairs weight $3m+2$, depth $m$ with $G_m$. For each fixed
$p\in\mathbb Q[x]$,
$$
   \boxed{\displaystyle
    \mathscr D_m\int p\,d\rho
         = -\frac{2^{h+1}h!(h-2)m!}{m+1}\,p(0)L_m .}              \tag{4}
$$
In particular the unscaled moments of every positive index have zero
projection. The mass and the positive weight $(1-x)^d$ give exactly
the same projected answer. This identifies the extra information
in comparing **two backgrounds**, while the full-boundary moment
from one fixed background has zero projection, as shown in
[the earlier paper, §4](../momenttransfer/centered.md).

### Consequences and interpretation

Write $M_{i,r}=\int x^r d\mu_i$. Equation (2) is a finite formula for
the standard response difference using the original triangle observables,
$$
       \Gamma_E^0-\Gamma_O^0
         =\sum_{r=0}^{d}(-1)^r\binom dr(M_{E,r}-M_{O,r}).
$$
It is immediate from $\cosh^h y(1-\tanh^2 y)^d=1$. The inputs $M_{i,r}$
are measured by boundary size $2r$ as in (9) of Odd forests. The
zeroth term is the unweighted average over the variable pair.

In the range of positivity of (3), all shifted moment matrices of
$\rho$ are positive definite. After applying (4) **entry by entry**,
every positive shift vanishes, and at shift zero only the top left
entry can remain. Its vanishing is equivalent to the original conjectured
nonvanishing failing at this $m$. The sign of a leading positive density
in (3) cannot determine this later, projected coefficient. Indeed
$L_2=-36$ and $L_3=1728$ already give opposite signs in (4). No argument
here proves that a different representation with a known sign factor
and a fixed-sign integrand is impossible.

## 2. Freezing the distance costs a uniformly small change in each gap

The internal positions have density proportional to
$\exp(-\sum_{i<j}|X_i-X_j|/N)$ modulo translation. To see this directly,
order the labels: a gap at rank $j$ has coefficient $j(N-j)/N$.
The orders have equal mass, giving the independent spacings in
[kernel.md](kernel.md). No extra physical assumption is needed.

Set $n=N-2$ and let $Y_1,\ldots,Y_n$ be the remaining coordinates
centered by **their own** mean. Fixing the two observed coordinates
at $-D/2,D/2$ modulo translation, write the others as $a+Y_i$.
Since the background sums to zero, its exponent involves $Y_i$
only. Removal of the $D$-dependent constants in the density and
integration in $a$ give a tilt of the free $n$-particle law by
$$
     K_D(Y)=\int_{\mathbb R}
         \exp\left(-\frac2N\sum_{i=1}^n(|a+Y_i|-D/2)_+\right)\,da . \tag{5}
$$
This uses $|v-D/2|+|v+D/2|=D+2(|v|-D/2)_+$. The coordinate
change has constant Jacobian. The tilt is permutation and reflection
invariant, positive, and bounded by $D+N/n$ by convexity. Let
$\mathbb E_D$ be expectation in this normalized tilted law. Thus
$$
        \frac{d\mu_i}{d\mu_*}=
            \mathbb E_D \exp(-q^{(i)}\cdot Y/N).                   \tag{6}
$$
The law of $D$ has positive density at every $D>0$, so these versions
suffice. Uniformity through the tail $D\to\infty$ is essential for
a measure comparison.

In decreasing position order write the free centered positions as
$$
 Y^0_{\pi(l)}=\frac{N}{n}\left(\sum_{j=l}^{n-1}\frac{V_j}{j}
                   -\sum_{j<l}\frac{V_j}{n-j}\right),
$$
where the $V_j$ are independent mean-one exponentials and the permutation
is independent uniform. Replacing one $V_j$ by $V_j+v$ changes the
sum of absolute displacements by $2N|v|/n$. Equation (5) gives
$$
       |\Delta\log K_D|\le 4|v|/n .                               \tag{7}
$$
The same two-sided ratio bound holds after integrating the **future**
independent exponentials with the past held fixed. Therefore each
successive conditional gap variable in the tilted law is stochastically
between exponentials of rates $1+4/n$ and $1-4/n$. Indeed the density
ratio to the first is increasing and to the second decreasing. For two
probability densities, a monotone ratio gives the asserted order by
the single crossing of their difference.

Couple the conditional inverses using successive independent uniform
variables, the same uniforms giving the free $V_j$. The new inputs
$\widetilde V_j$ then satisfy, simultaneously for every $j$,
$$
       \frac{V_j}{1+4/n}\le\widetilde V_j\le\frac{V_j}{1-4/n}.
                                                                    \tag{8}
$$
This is a coupling for each $D$ with bounds independent of $D$. The
permutation stays independent uniform since (5) is symmetric. In
particular, with $R_l=\frac{N}{n}(\sum_{j\ge l}V_j/j+
\sum_{j<l}V_j/(n-j))$,
$$
       |Y_{\pi(l)}-Y^0_{\pi(l)}|\le \frac{4}{n-4}R_l.              \tag{9}
$$
For a uniform rank $l$, $R_l$ has uniformly bounded exponential moments
at every fixed rate below one for all sufficiently large $n$. Indeed,
for $r_l=\min(l,n+1-l)$ the sum of its exponential coefficients is
at most $(N/n)(\log(n/r_l)+C)$, their squared sum is bounded, and
$-\log(1-z)\le z+C_\alpha z^2$ on $[0,\alpha]$ for any $\alpha<1$.
Averaging $(n/r_l)^\beta$ for $\beta<1$ gives the claim. Consequently
all fixed joint polynomial moments in (6) differ from the free moments
by $O(N^{-1})$ by (9), telescoping products and Hölder. The constants
may depend on the number and degrees of the factors but not on $D$.

## 3. The leading coefficient of the contrast

For fixed $h$ there are at most $2^{h-1}$ nonzero charges. The free
law here is the original $n$-particle law times $N/n$. Its fixed
joint moments on distinct labels are the independent logistic moments
up to $O_h(N^{-1})$ by [the fixed-label expansion, §§1–2](../third/depth.md).
The independent limit also follows from the rank estimates in
[uniform.md](uniform.md), with a weaker rate. The one-label limiting transform is
$M(z)=\pi z/\sin(\pi z)$.

Put $P_j(q)=\sum_i q_i^j$. At **every** $D$ the Taylor term of degree
$j$ in (6) is symmetric in the charges, hence a polynomial in the
$P_l$ of total weighted degree $j$. The exact identity
$$
  \sum_{i\in E} e^{z q_i}-\sum_{i\in O}e^{z q_i}
        =(2\sinh z)^h                                             \tag{10}
$$
means that the terms of degrees below $h$ cancel even **before**
taking a limit. The degree $h$ term, without $N^{-h}$, can now be
evaluated to $O_h(N^{-1})$ by the independent limit. In the independent
model the transform is $\prod_i M(z q_i)$, whose logarithm is
$\sum_{l\ge1}\zeta(2l)z^{2l}P_{2l}/l$. Consequently the coefficient
difference is
$$
     \frac{2\zeta(h)}{h}\Delta P_h
          =2^{h+1}(h-1)!\zeta(h).
$$
The uniform exponential bound after (9) controls the Taylor remainder
in (6) by $O_h(N^{-h-1})$. Each of the two individual expectations
is $1+O_h(N^{-2})$ by reflection. This proves (3). The leading
coefficient belongs to the ordinary logistic limit, not to the
depth-$m$ quotient.

## 4. The prescribed projection

Return to the **unconditioned** formula (1). In the background variables
alone, every Taylor term of degree $<h$ cancels by (10), after averaging
their labels at fixed observed pair. This is a finite polynomial
identity and holds also for the prescribed lift obtained by symmetrizing
the marked positions first. The explicit degree-$h$ term uses only
$p(0)$ from $\cosh^h(D/N)p(x)$. Terms of larger degree leave internal
order $<m$ and are killed by the fixed-label depth bound. The Taylor
argument is justified as in [spin.md, §4](spin.md). The estimates here
are for fixed $h$ and a fixed polynomial, without any growing-depth
passage through a motivic expansion.

Now use the exact-support rule in that section and denote the internal
test by $\Lambda_m$. In the spin projection the homogeneous response
for one charge list is
$$
 \frac1{k!}\sum_{i_1,\ldots,i_k\ {\rm distinct}}
       H(q_{i_1},\ldots,q_{i_k}),\qquad
 H(c)=\frac{\Lambda_m(c\cdot X)^h}{h!}.
$$
For any labelled monomial in $H$, imposing distinct indices by partition
inversion gives coefficient $(-1)^{k-1}(k-1)!$ on the single-block
term $P_h$. All other blocks have sizes in weighted degree below $h$,
so their products cancel by (10). Multiplication by
$H(\mathbf1)=(-1)^{m+1}8m\,m! L_m$ from [kernel.md](kernel.md)
gives
$$
     p(0)\,\frac{(-1)^{k-1}}k\,2^h h!\,H(\mathbf1)
       =-p(0)\,\frac{2^{h+1}h!(h-2)m!}{m+1}\,L_m,
$$
proving (4). This proof also gives the identical constant for the
logarithm of the standard ratio, since the ratio starts at one,
the contrast at degree $h$, and multiplying by another nonconstant
spin term leaves too little internal order. Our $E-O$ direction reverses
the $+-(-)$ in [Odd forests, (12)](../hamming/Odd_forests_and_brackets.pdf#page=10).

## 5. Exact whole-interval certificates at the original small sizes

[fixed_density.py](fixed_density.py) proves strict positivity for
$(h,N)=(4,11),(4,13),(6,35)$ on **all** $0<x<1$.
The first and third are the unpadded sizes. These are separate small
certificates, not the depth-$m\ge2$ assertion. The
[output](fixed_density.txt) is reproduced by the following finite scheme.

Order the two distinguished seats from left to right. Write $u=D/N$.
Ignore the common positive $\cosh^h u$ and use the $u$ density prior
to pushing forward. With a multiset of $n=N-2$ background charges
$q_j$ of multiplicities $n_j$, let $c$ give the processed counts,
$t=\sum c_j$, $s=\sum c_j q_j$. Write $b_t=t(N-t)$, and
$$
        A_c=b_t+s,\quad r_c=b_{t+1}+s,\quad B_c=b_{t+2}+s .
$$
Each internal rate is positive since every prefix charge has absolute
value at most $h$ times the size of the smaller side. Integrating
all gaps outside the two distinguished seats gives vectors
$$
 P_c=\frac{\sum_j(n_j-c_j+1)P_{c-e_j}}{A_c},\qquad
 T_c=\frac{\sum_j(n_j-c_j)T_{c+e_j}}{B_c}.
$$
Use $P_{\mathbf0}=T_{\mathbf n}=1$ at their respective endpoints
and omit invalid indices. Between the seats use a column vector $V(u)$
satisfying
$$
    V(0)=P,\qquad
    V'_c=-r_c V_c+\sum_j(n_j-c_j+1)V_{c-e_j}.
$$
Indeed one gap has kernel $e^{-r_c u}$ on the nonnegative half-line,
and each new arrival convolves with the next such kernel. The desired
density is
$$
         \frac{2(N-1)!}{N}\, T^{\mathsf T}V(u).
$$
The constant is $2\prod_{j=1}^{N-1}b_j/N!$, the two orders of the
seats times the free normalization. All path multiplicities above
count labels.

Take the difference $f$ of these last scalar functions $T^{\mathsf T}V$
for $E,O$ without the common constant. List all $r_c$ in descending
order, repeating each rate once for every distinct level $t$ where
it occurs in either table. This gives $r_1,\ldots,r_J$. Put $f_0=f$,
$f_j=(\partial_u+r_j)f_{j-1}$. The program certifies the corresponding
vectors are zero after $J$ steps and that $f_j(0)>0$ for every
$0\le j<J$, using common integer denominators. Solving this first-order
chain backwards proves $f(u)>0$ for every $u\ge0$. Equivalently,
$$
      \mathcal L f(z)=\sum_{j=1}^J
            \frac{f_{j-1}(0)}{(z+r_1)\cdots(z+r_j)} .             \tag{11}
$$
At $h=6,N=35$ there are 746 positive coefficients. As an independent
check, the average of the normalized transform at $z=\pm t$ for
$t=0,2,\ldots,h$ agrees exactly with the unsplit path sum difference
with two additional charges $t,-t$.

## 6. What the results do and do not settle

The comparison for large $N$ is stronger than the ordering of finitely
many moments. The operation in (4) is nevertheless a high-order
coefficient extraction. A nonzero polynomial divisible by $x$ can
already have strictly positive integral and exactly zero projection.
No estimate on the size of the positive density in (3) alone excludes
$L_m=0$. A simultaneous result for large $h$ and $N$ is given in
[uniform.md](uniform.md). Positivity at every admissible size, including
all intermediate finite cases, is not asserted.

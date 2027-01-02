# The exact pure Tate lattice and a depth-sensitive denominator

**柴原勇太 (Yuta Shibahara, corcondor) × AI**, 2 January 2027 JST.
Unrefereed companion to the [interval calculation](tate.md).
Shibahara asked about the information that survives summation, its
first binary digits, and the connection with arithmetic periods.
The proof and algorithm in this note were developed by AI.

## 1. Three different lattices

Throughout, a Tate identity means a **motivic identity**, not the
recognition of a complex number by floating-point evaluation.
Write $\tau$ for the Tate period with complex value $2\pi i$. For
a class of inputs let the lattice be the group of rational $c$ for
which $c\tau^w$ is an integer linear combination of the indicated
weight-$w$ inputs. Set
$$
 a_p(w)=r+\nu_p(r!),\quad r=\lfloor w/(p-1)\rfloor,\qquad
 M_w=\prod_p p^{a_p(w)}.
$$
Only primes $\le w+1$ contribute to $M_w$. In particular
$a_2(w)=w+\nu_2(w!)$.

**Theorem 1.** For $w\ge1$ the following lattices are exact.

* With only convergent, ordinary motivic MZVs the answer is
  $M_w^{-1}\mathbb Z$ for even $w$ and zero for odd $w$.
  In fact, with maximum depth $d$ and even $w$,
  $$
      \nu_p(c)\ \ge\
      -\min\{a_p(w),\ \nu_p(w!)+\kappa_p\min(d,w/2)\},
      \quad \kappa_2=2,\quad \kappa_p=1\ (p>2).                 \tag{1}
  $$
  We do not assert optimality of (1) at each fixed depth.
* For the punctured-line path inputs of [§1 of the denominator
  lemma](tate.md), but over $\mathbb Q$, including rational
  tangential basepoints, the answer is
  $(2^{\lfloor w/2\rfloor}M_w)^{-1}\mathbb Z$.
* More generally for these inputs over $K=\mathbb Q(\mu_N)$,
  set $M_w(K)=\prod_p p^{e_p}$. For odd $p$ use $e_p=a_p(w)$
  if $p\nmid N$. At $2$ if $4\nmid N$ use
  $e_2=a_2(w)+\lfloor w/2\rfloor$. In every remaining case
  put $e_p=w\nu_p(N)+\nu_p(w!)$. The lattice is
  $M_w(K)^{-1}\mathbb Z$. In particular $M_w(\mathbb Q(i))$
  equals $D_w$ of the lemma.

Every pole, endpoint and nonzero tangential vector in the path
statements is individually rational over the specified field.
Products of total length $w$ are allowed. The denominator of an
individual integral, or of a coefficient in an unrelated coordinate
system, is not the subject of this theorem. For instance, **on the
single chord** with the two fixed letters, the pure Tate lattice is
exactly $(4^w w!)^{-1}\mathbb Z$. The [basis theorem](theorem.md)
shows that just the repeated zero word is available, since it equals
$(-\tau/4)^w/w!$ and the words are motivically independent.

The numbers $a_p$ already occur in
[Alekseev, Podkopaeva and Ševera, (17) and Theorem 3.4](https://arxiv.org/pdf/1002.2331#page=6).
We use the same kind of Galois-stable associator estimate. For the
MZV application we realize the specialization directly as a projector
on **the given Betti paths**. An arbitrary rational associator is
not automatically known to respect every motivic MZV identity.
We also keep the count of each letter. This leads to (1) and to
a [binary rule](balanced.md) for the leading digit, including after
integer addition.

## 2. Upper bound for the paths and witnesses for sharpness

The product-of-operators proof in [tate.md](tate.md) works verbatim
over $K$. Indeed the image in $\mathbb Z_p^\times$ consists of
all units if $\nu_p(N)=0$, and the units $1\bmod p^{\nu_p(N)}$
otherwise. This follows by specifying exponents on roots of unity
of order $\operatorname{lcm}(N,p^j)$ and taking inverse limits.
Choose a primitive root modulo $p^2$ in the unrestricted odd case,
$3$ in the unrestricted dyadic case, and $1+p^{\nu_p(N)}$ in the
remaining cases. In the middle case $\nu_2(3^k-1)$ is 1 at odd $k$
and $2+\nu_2(k)$ at even $k$. Hence the valuation sum is
$w+\lfloor w/2\rfloor+\nu_2(w!)$. This proves the asserted bounds.

**Divided powers.** If $P$ is an integral linear combination of
nonempty words on a single path, $P^m/m!$ is still an integral
linear combination of shuffle words. First expand by the multinomial
formula. For identical input words the permutations of the labelled
copies act freely on the placements and do not change the output word.
When all inputs are admissible MZV words, the outputs are admissible.

For each odd unramified prime $p\le w+1$, take $k=p-1$, $r=\lfloor
w/k\rfloor$. The motivic even zeta formula is
$$
   \zeta^{\mathfrak m}(k)/\tau^k=-B_k/(2k!).
$$
See [Brown, §2](https://arxiv.org/pdf/1102.1312#page=8) for the
motivic Euler relation, with constants from
[DLMF 25.6](https://dlmf.nist.gov/25.6). The
[von Staudt–Clausen theorem](https://dlmf.nist.gov/24.10)
gives $\nu_p(B_k)=-1$. The witness
$\zeta^{\mathfrak m}(k)^r/r!$ has relative valuation exactly
$-a_p(w)$. For the path lattice multiply by $\tau^{w-kr}$.
For the even MZV lattice multiply by $\zeta^{\mathfrak m}(2)^{(w-kr)/2}$.
There is no loss at $p=3$ since the remainder there is zero.
For $p\ge5$, $-1/24$ is a unit at $p$. The witness at 2 for
even MZV weight $w=2s$ is $\zeta^{\mathfrak m}(2)^s/s!$ since
$3s+\nu_2(s!)=a_2(2s)$.

At a prime with the last formula for $e_p$ use an arc on
$\mathbb G_m$ from 1 through angle $2\pi/p^{\nu_p(N)}$ and the
word of $w$ copies of $dz/z$. Its value is
$\tau^w/(p^{w\nu_p(N)}w!)$. The logarithm identity follows
motivically by the power map. At unrestricted 2 write $w=2s+t$
with $0\le t\le1$. On $0\to1/2$ with unit tangent at zero,
$$
 P=\operatorname{Li}_2^{\mathfrak m}(1/2)
      +\tfrac12(\log^{\mathfrak m}2)^2
    =\zeta^{\mathfrak m}(2)/2=-\tau^2/48 .
$$
In fact splitting the admissible word $01$ at $1/2$ and reversing
the upper segment with $z\mapsto1-z$ gives exactly $2P$.
Both summands of $P$ are integral words, since the square divided
by 2 is a repeated letter. Use $P^s/s!$ and multiply by
$(\tau/2)^t$ from a half-circle. Its denominator exponent at 2 is
$4s+\nu_2(s!)+t$.

Finally $\tau^w$ itself is available in the path lattice. In the
even MZV lattice use $(-24\zeta^{\mathfrak m}(2))^{w/2}$.
Bézout applied to this and the separate witnesses produces the
claimed reciprocal of the full denominator. No single witness
is required to be a unit at every other prime. The vanishing at
odd MZV weight follows already from the reality of MZVs and the
nonzero imaginary value of an odd Tate power.

## 3. A multiplicative projection on paths

We prove the MZV upper bounds, retaining more information than absolute
weight. Fix $p$ and a Galois element $g$ over $\mathbb Q$ whose
cyclotomic character $u$ generates the units modulo $p^2$ for odd $p$.
At $p=2$ choose $u=5$. Such choices exist. In particular $u$ has
infinite order. Consider paths on $\mathbb P^1-\{0,1,\infty\}$ for
the unit inward tangents at 0 and 1. Use the augmentation filtration
$F$ of [the denominator lemma](tate.md) and the same Betti and
pro-$p$ comparisons. The associated graded is the tensor algebra
on the two positive local loops $X,Y$ about 0 and 1. More precisely,
at each pair of endpoints use the canonical classes of paths in
degree zero, and insert the indicated loop differences for higher
degrees. Conjugation of a loop does not change its initial class.

On lengths through $m$, $g$ has scalar $u^j$ on each graded piece
$j$. Its annihilator divides $\prod_{j=0}^m(T-u^j)$, with distinct
roots. Identify the $u^j$ eigenspace with the $j$th graded piece by
reduction modulo $F^{j+1}$. This splitting commutes with truncation
and composition. Indeed composition preserves degrees on the
associated graded and is equivariant, so two eigenvectors of degrees
$i,j$ have product of degree $i+j$ (zero if truncated).

Write $H_\gamma$ for the resulting series of a path $\gamma$, with
later steps on the left. Thus its homogeneous component $m$ is the
top class of
$$
       \prod_{j=0}^{m-1}\frac{g-u^j}{u^m-u^j}\,\gamma .         \tag{2}
$$
The series has constant 1, is multiplicative, and satisfies
$H_{g\gamma}(X,Y)=H_\gamma(uX,uY)$. The two positive small loops
at their own tangents have series $\exp X,\exp Y$. For instance
the logarithm of the first transforms by $u$ exactly and has
initial term $X$. The identities extend to pro-$p$ paths by
continuity at every finite truncation.

This determines a specialization for every proposed motivic
relation of weight $m$ as in §1. Apply (2) on the Betti variable.
On $c\tau^m$ it is the identity. On an integral word in
$dz/z,dz/(z-1)$ the result is its matching word coefficient in
$H_\gamma$ times $\tau^m$, by the top graded winding-number
pairing. For products take total degree, or first shuffle on the
common path. In particular a pure Tate coefficient $c$ is the same
linear combination of these **$p$-adic** word coefficients for
every allowed $g$. For a single non-Tate word we are not giving
a $p$-adic valuation of its complex value.

## 4. Keeping both letter counts

Use $\gamma$ from 0 to 1 and write $H=H_\gamma$. The discrepancy
between $g\gamma$ and $\gamma$ is a based pro-$p$ loop at the
start. Its Magnus series $f$ in the two loop differences has
integral coefficients over $\mathbb Z_p$. The abelianized loop is
zero: the two maps $z$ and $1-z$ to the multiplicative group
give trivial Kummer ratios, with the directions at 0 and 1
included. Explicitly the leading unit of each map at its zero
along the chosen tangent is 1, its value at the other end is 1,
and the path uses the positive real branches at every level.
Hence $f-1$ has **both** letters in every word. With our order
of composition,
$$
 H(uX,uY)=H\,f\big(e^X-1,\ H^{-1}(e^Y-1)H\big).                 \tag{3}
$$
This is the stable-associator recursion in the present convention.

For odd $p$, (2) immediately supplies $a_p(m)$ as in (1).
At every prime we now prove for every word $W$ of length $m$
with $i$ occurrences of $X$ and $j$ of $Y$,
$$
    \nu_p[W]H\ \ge\ -\nu_p(m!)-\kappa_p\min(i,j).              \tag{4}
$$
For $p=2$, $2\min(i,j)\le m$, so this gives the missing
$a_2(m)$ bound as well. It suffices to prove (4) with $j$ and
with $i$ separately.

For the $j$ bound, induct on $m$, using the same estimate for
$H^{-1}$ by the geometric series (multinomial factors are integral).
Subtract $H$ in (3) and divide in degree $m$ by $u^m-1$.
Each summand contains positive-length exponential blocks of
both types and only shorter coefficients of $H,H^{-1}$.
Multiply by $p^{\kappa_p j}m!$. If $B$ is the total length
from the $Y$ exponential blocks, pick one of these of length
$b\ge1$. Besides the integral normalized coefficients of the
shorter series there are
$$
       p^{\kappa_p B}\quad\text{and}\quad
       \binom{m}{b,\ \text{all other lengths}} .
$$
The multinomial has valuation at least $\nu_p(m)-\nu_p(b)$
by marking a place in the block of length $b$. Thus the available
valuation is at least
$\kappa_p B+\nu_p(m)-\nu_p(b)\ge\kappa_p+\nu_p(m)$,
enough for $u^m-1$. Interchanging the two kinds of blocks gives
the $i$ bound. This proves (4), and hence (1) and Theorem 1.
$\square$

**Extension at two.** Consider any finite system of rational
punctured lines as in §1; use affine charts with a rational
puncture at infinity. For every marked point, including an
auxiliary rational tangent at each finite puncture, evaluate
every $z-z_i$, using its leading coefficient at a pole or a
zero. Include leading coefficients at infinity if used. Suppose
the rational ratios of these values for the *same* function at
pairs of endpoints, across all the systems, generate a subgroup
of $\mathbb Q^\times/\mathbb Q^{\times2}$ not containing the
class of 2, even after adjoining $-1$. For example all data
may be chosen with these ratios of odd numerator and odd denominator.

Then the path lattice of this system has dyadic exponent at most
$a_2(w)$ rather than $a_2(w)+\lfloor w/2\rfloor$.
Choose $g$ with character 5 fixing all the required square roots.
This is possible since the only quadratic characters of the
2-power cyclotomic tower come from $-1,2,-2$, and a multiquadratic
field meets it in a multiquadratic subfield. Character 5 fixes
$i$. Thus every path discrepancy has **even** linear Magnus
coefficients by the degree-two Kummer covers. Use (3) on all paths
simultaneously, with each exponential conjugated by the transport
to the corresponding auxiliary tangent. Normalize by $2^m m!$.
If the positive exponential lengths are $b_1,\ldots,b_l$, they
supply at least
$$
        \nu_2(m)+\sum_j (b_j-\nu_2(b_j!))
        =\nu_2(m)+\sum_j s_2(b_j).
$$
Indeed the falling factorial from the total exponential length
contains $m$, and the multinomial on the remaining lengths is
integral. For $l\ge2$ this suffices. At $l=1$ the missing factor
of 2 comes from the even linear coefficient. Products preserve the
bound by the same multinomial argument. In the class allowing
all such systems this is sharp: the MZV witnesses handle even
length, and multiplication by a half-circle gives the extra
factor of 2 for odd length. The square-class condition is
sufficient, not claimed necessary for individual paths.

[Proof of the first digit rule](balanced.md) ·
[Small exact tests](optimal.py) · [Output](optimal.txt)

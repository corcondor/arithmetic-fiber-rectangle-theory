# A tail bound for cancellations at the upper end

**Yuta Shibahara (corcondor) × AI**, 1 January 2027. Unrefereed.
This is the analytic part of [the law theorem](law.md). The proof
works on a fixed chart $m=Qk+\delta$, $Q=2^a$, $a\ge1$ with $k$ odd,
and uses the isometric coordinate $w=(F_\delta(k)-1)/2$ of that
note. All constants in the probability bound are uniform in the
chart. The distribution is normalized Haar measure in $w$.

There are potential poles at arbitrarily small scales. Replacing
the full series by a single analytic function on an ordinary binary
ball would overlook this issue. We use only finite meromorphic
truncations, controlling their variation uniformly.

## 1. Analytic estimates on four charts

For $I\ge1$ use $H_I(w)$ equal to (7) of [the one-end proof](left.md)
with both sums cut at $I$, including the constant. Use the removable
quotient at every lower denominator. At the upper end keep any
possible pole. For $\omega\in\mathbb Z_2$ and $t\ge2$, let
$v_t$ be the Gauss valuation of $H_I$ on
$w=\omega+2^t z$, $|z|_2\le1$. For a restricted power series this
is the least valuation of its coefficients. For a quotient take
the difference. Multiplicativity follows by reducing two series
of Gauss valuation zero modulo two and multiplying the resulting
nonzero polynomials.

We first justify the use of this norm on each class modulo four
in $w$. The inverse of the parameter change is analytic with
$m=m_0+2^{a+4}g(z)$ on that class, where $m_0=m(\omega)$ and
$g$ is integral, congruent to $z$ modulo two, with constant zero.
Indeed $\Lambda$ has all coefficients divisible by eight. The
equation $b(m)-b(m_0)=4Q\cdot4z$ gives a contraction for $g$
in restricted series. In particular $s=m-\Lambda(m)$ also has
the same linear behavior as $m$ at this scale.

Use Gauss bounds for the Laurent coefficients $t_l$ of (3) in
the one-end proof. On any parameter ball of step $2^e$ in $m$,
$e\ge5$, we have
$$
        \nu_{\rm G}(t_l)\ge l/2,\qquad
        \nu_{\rm G}(t_{-l})\ge l/8\quad(l>0).                 \tag{1}
$$
Here is a justification including the smallest values of $a$.
The estimates (5) in that proof use only integral coefficients
and $\nu(f)\ge2$ and remain valid in Gauss norm. Each positive
power after integration has at least one extra digit at slope
$1/2$ by $l/4-\nu(l)\ge-1$. For the negative side the proof
at slope $1/8$ applies unchanged when $\nu_{\rm G}(f)\ge3$.
In the case $m\equiv1\bmod4$, $f/4\equiv1\bmod2$ even as
a series in the parameter. The exceptional coefficients of $J$
at $-2,-4$ are both $2\bmod4$ in that ring. The factorization
with $E_*$ of the one-end proof therefore works in this norm:
the remaining exponent has ordinary Gauss valuation at least two,
and the exceptional factor has valuation at least $l/2$ in
degree $-l$. For the static power use a fixed value of $m$
in the ball and the exponential of the varying part times
$\log(-a(u))$, of weighted valuation at least $-1$ by
[the lifting proof](lifting.md). The step $2^e$ pays for this.
This proves (1) and convergence in the parameter on using slightly
smaller Laurent weights.

In the four classes we may take $e=a+4$. The binomial estimate
from [the lifting proof](lifting.md) gives a loss at most
$i/2^e\le i/32$ for $p_i=i\binom{m-1}i$. In the sums for
$B_i^\pm$ the loss at most $r/32$ at the $r$-th term is covered
by (1). In particular the two numerators have Gauss valuations
at least $3i/32$ (lower), $15i/32$ (upper).
The denominator $s+i$ has Gauss valuation
$\min(\nu(s(m_0)+i),a+4)$. In the case of equality with $a+4$
divide by the vanishing linear factor using the lower-end
cancellation. This preserves the numerator bound before
subtracting $a+4$, exactly as in the lifting proof.

If $i+\delta\ne0$, the lower denominator costs at most
$\log_2 i+4$: a valuation exceeding $\nu(i+\delta)$ requires
$\nu(i+\delta)=a$. For $i=1,\delta=-1$ the cost is $a$.
If $a\ge5$ use the larger parameter ball $m=-1+32z'$.
The numerator there has nonnegative Gauss valuation and vanishes
at $z'=0$. The factor $s+1$ is $32z'$ times an analytic unit.
Consequently the quotient on that ball has valuation at least
$-5$. For $a<5$ the cost is already bounded. The upper denominator
$b-i$ on a class modulo four in $w$ costs at most
$\log_2(i+2)+3$, by comparing $i-2\delta$ with $b-2\delta$
of valuation $a+1$. We obtain
$$
                v_2\ge-8.                                    \tag{2}
$$
In (2) the subscript on $v$ is the ball depth. For instance the
lower bound $3i/32-\log_2 i-4$ exceeds $-8$ for all $i\ge1$.
These estimates also give the uniform lower-end convergence used
in the law proof.

## 2. An initial upper bound on all eight smaller balls

We claim for every $I\ge31Q$ and every center that
$$
                          v_3\le0.                            \tag{3}
$$
For the ball $w\equiv0\bmod8$ take a positive odd $k<32$ with
$w\equiv8\bmod16$. Then $\nu(F(k)-1)=4$ and no secondary
candidate of the even or odd table is possible: its odd index
$j$ would satisfy $3\le j<16$ and $\nu(F(k)-j)\ge6$, which
requires $j\equiv1\bmod16$. Thus $S_m/B_m$ is a unit by
[the even](count.md) and [the odd](odd.md) tables, except
when $Q=2,\delta=-1$. In this exception the actual pole at
$w=0$ has residue of valuation $T-1=3$. Multiplying $H_I$
by $w$ and by the other pole factors on the ball, then evaluating
at zero, shows $v_3\le3-3=0$. Each other factor evaluated there
has valuation at least its Gauss valuation.

On every other ball take the two positive odd $k<32$ giving
that class of $w$. They differ by 16 and $\nu(F(k)-1)\le3$.
They cannot both have secondary candidates. Otherwise the two
odd indices below 16 would have difference of valuation four,
by isometry and the lower bound six for the tests at $j\ge3$.
Choose the input with none. The first term is below threshold.
For $k=1$ there is no admitted index at all by (1) of the
one-end theorem. In all cases chosen for unit evaluation we
therefore have $B_m\ne0$ and $S_m/B_m$ a unit.

To justify this evaluation for the truncation, $m\le31Q$
ensures that all integer summands are present. Extra lower
terms vanish even after removal. Extra upper terms vanish unless
$b=i\ge m$. At such a coincidence $p_i$ has a simple zero as
a polynomial in $m$, with derivative of valuation
$-\nu\binom{i-1}{m-1}$ from its product formula. Also $b'$
has valuation one. Hence the removable value has valuation at least
$$
              \lceil11i/16\rceil-1-\lfloor\log_2(i-1)\rfloor
              \ge1\qquad (i\ge2\text{ even}).
$$
The binomial bound follows by counting carries or factorial
valuations. The parity is unchanged. A unit value implies (3)
if there are no poles elsewhere on the ball. In general an
evaluation too close to another pole could invalidate that
inference. We give the necessary extra check next.

For each pole center $n$ in the ball, subtract $c_n/(w-n)$.
At depth 3 its Gauss valuation is at least one, by (5) in the
law proof and $T>4$ for the first pole when the ball contains
that center and we are using unit evaluation. Its value at the
chosen input is also even: for $i_n<m$ this follows from strict
inequality below threshold and the absence of secondary candidates
in the proofs of the two tables, since the removed analytic part
is even by §3 of the law proof. For $i_n\ge m$ use $A_n(w)=0$
at the input and the same difference bound. A zero residue entails
no subtraction. We now have a function analytic throughout the
ball with unit value at the input. Its Gauss valuation is at most
zero, and restoring the subtracted fractions does not change it.
This proves (3).

## 3. The slope calculation

For an analytic power series about $\omega$, the Gauss valuation
is the minimum of the affine functions $\nu(a_j)+jt$. It is
concave in $t$. Each pole factor $w-n$ in the denominator
subtracts $\min(t,\nu(\omega-n))$, so
$$
          v_{t+1}-2v_t+v_{t-1}
          \le \#\{n:\ i_n\le I,\ \nu(\omega-n)=t\}.
                                                               \tag{4}
$$
One can include canceled poles on this right side. The following
cutoff is essential for uniformity in $I$.

Define $W(t)=8(t-3)+(t-3)(t-2)/2$ for integer $t\ge3$.
We claim $v_t\le W(t)$, and the right side in (4) can be
restricted, for $t\ge4$, to
$$
               3n\le W(t+1)+t+3.                             \tag{5}
$$
In fact the $i_n$ summand has Gauss valuation at depth $r\ge2$
at least
$$
          \lceil15i_n/32\rceil-a-2-r\ \ge\ 3n-2-r .
$$
The first inequality uses (1) and the exact denominator $4Q(w-n)$.
The second follows at the smallest $Q=2,\delta=-1$ and increases
with $Q$ and $n$. For the induction remove the entire summands
violating (5) at the three successive radii. Their valuations
exceed $W(t+1)$ at all three. At the middle radius and also at the preceding radius
if $t>3$, they do not affect the norm by induction. In the
initial step $t=3$ the shortened sum still satisfies (2),
which is all we need for the preceding radius.

The bound in (5) implies $n<2^t$ and $n\le t^2$ for $t\ge3$
by direct comparison of the quadratic with these bounds.
Thus at most one retained index has $\nu(\omega-n)=t$.
For the shortened sum (4) gives a first increment at most
$0-(-8)+1=9=W(4)$ from (2)–(3). More precisely it gives
$v_4\le9$ and $v_4-v_3\le9$. Thereafter each successive
increment increases by at most one. Since
$W(t+1)-W(t)=8+(t-2)$, the shortened sum at depth $t+1$
has valuation at most $W(t+1)$. Restoring the discarded terms
therefore preserves this value. This proves the induction.
For the starting step $t=3$ we used the lower bound (2)
for the shortened sum. No comparison of two second differences
at $t=3$ is needed.

There is a stronger bound. Along any path of centers given by
a fixed $\omega$, suppose an index in (5) with exact distance
valuation $t$ occurs and the next one occurs at $t'>t$.
The two indices differ by a nonzero multiple of $2^t$. The
first is below $2^t$, so the second is at least $2^t$.
Consequently $(t')^2\ge2^t$. Starting at $t\ge8$ two such
steps take $t$ at least to $2^t$, since $2^{t/2}/2\ge t$.
Up to depth $r$ this allows at most $7+2\log^* r$ increases
including the small depths. Summing the increment bound gives,
uniformly in $\omega,I,Q,\delta$,
$$
                    v_r\le r(16+2\log^* r)\quad(r\ge3).      \tag{6}
$$

## 4. Counting the small values

Fix a large positive integer $h$ and take $I=256(Q+h)$.
Denote by $J$ the number of $n\ge0$ with $i_n\le I$.
Then $J\le65+32h$. On a ball of depth 2 the analytic function
$$
                  P_I(w)=H_I(w)\prod_{n<J}(w-n)
$$
has at most $8+J$ as the **largest** index attaining its Gauss
minimum on each of the depth-3 subballs. Indeed that index is
at most the increase of its Gauss valuation from depth 2 to 3,
by using its minimizing monomial at the smaller ball with the
same center. Each linear factor adds at most one to this increase.
Use (2) and (3) for $H_I$.

On passing to two child balls the sum of these largest indices
cannot increase. Divide a series by its Gauss content and reduce
modulo two. The resulting nonzero polynomial has degree equal
to the parent index. If the multiplicity at a residue is $d$,
the coefficient in degree $d$ after translation is a unit.
After scaling by two, its valuation is $d$ and every coefficient
in higher degree has larger valuation. Thus the corresponding
child index is at most $d$. Sum over the two residues. This
proves that at **any** depth $r\ge3$ at most $8(8+J)$ balls
can have positive index for $P_I$.

At a point away from the finitely many denominators,
if $\nu(H_I(w))\ge h$ and $r(16+2\log^* r)<h$, its depth-$r$
ball has positive index. Otherwise the numerator has constant
valuation on that ball, and the denominator valuation at the point
is at least its Gauss valuation. This would give
$\nu(H_I(w))\le v_r<h$ by (6).
The Haar measure of the test for $H_I$ is consequently at most
$8(8+J)2^{-r}$.

The omitted lower terms have valuations greater than $h$
by §1. For an upper term with $i>I$ to have valuation less
than $h$ requires a denominator satisfying (3) in the law
proof. The total measure of these balls is at most
$\sum_{i>I}2^{a+2+h-\lceil11i/16\rceil}<2^{-h}$.
Choosing $r=\lfloor h/(17+2\log^* h)\rfloor$ for $h$ large
proves the claimed bound
$$
 \Pr(\nu(H_\infty)\ge h)
 \le 8(73+32h)2^{-\lfloor h/(17+2\log^*h)\rfloor}+2^{-h}.
$$
In particular $H_\infty$ does not vanish on a set of positive
Haar measure. The finite truncations were used only on the stated
balls. No global continuation through a dense set of poles has
been assumed.

# An invariant subspace removes the entire lower end

**Yuta Shibahara (corcondor) × AI**, 1 January 2027. Unrefereed.
Shibahara asked for a constraint coming from the actual Lie recursion.
This proof uses its adjoint differential equation and a local branch
on which a specific subspace is invariant. It uses no sign hypothesis.

## 1. Statement about the original numbers

For $m\ge1$ let
$$
 S_m=\frac{L_m}{4^{m-1}(m-1)!},\qquad
 s=m-\Lambda(m),\quad b=m+s,\quad B_m=\binom{b-1}{m-1},
$$
where $L_m$ belongs to the original single bracket. Write $\nu=\nu_2$
and $\nu(0)=+\infty$. A **failure** means that
$\nu(S_m)=\nu(B_m)<\infty$ does not hold. This includes every
integer zero of $L_m$. It also includes nonzeros, as proved in
[the counting note](count.md).

**Theorem.** Write $m=Qk+\delta$, $Q=2^a$, $a\ge1$, $k$ odd,
$\delta=0$ for even $m$ and $-1$ for odd $m$. Put
$$
 d=\nu(f(m))=1+2\nu(m)+\nu(m+1),\qquad
 \tau=\frac34-\frac1{2^{d+2}},\qquad
 F_\delta(k)=k-\frac{\Lambda(Qk+\delta)}{2Q}.
$$
If there is a failure then **only the upper end is needed**:
there exists an odd $j$ with $1\le j<k/2$ such that
$$
 \boxed{\displaystyle
 \nu(F_\delta(k)-j)\ge
       \left\lceil\tau(2Qj+2\delta)\right\rceil-a-1.}           \tag{1}
$$
The earlier [two-end criterion](../adjacent/edges.md) also required
the possibility of $m+i$ close to $\Lambda(m)$ with small $i>0$.
Here its entire contribution to the normalized formula is integral
and even, however close that approximation is. The upper end
$2m-i$ survives. We give an exact partial fraction formula for it
below, including the binomial factor omitted from (1).

## 2. The coordinate and the static equation

Use $W,V,D,K,f,G,U,M,R,\Lambda$ of [the radius proof](radius.md).
Keep $v(u)$ for the series in [the inverse proof](inverse.md), so
$u=W$, $V=u v$, $x=u(1-u a(u))$. The integer $a$ in (1) has no
role in the function $a(u)$. Now put
$$
 \zeta=u a(u),\qquad y=1-\zeta,\qquad
 \zeta'=d\zeta/du,\qquad x=u y.
$$
Here $y$ differs from the earlier coordinate of the same name.
Since $a(0)=-1$, $u$ is an integral series in $\zeta$. The upper
coefficient bound of the inverse proof is preserved by this inversion:
after scaling $X=2^{3/4}u,\ Z=2^{3/4}\zeta$, the inverse of
$Z=X a(X/2^{3/4})$ is integral with unit linear term.
In particular $u\equiv\zeta,\ v\equiv\zeta'\equiv1\bmod2$
where the second pair denotes the two unit series. All three
can also be expanded about $\zeta=1$.

Take the static series $C$ defined by
$$
 C+2\partial_x(W^3\partial_x C)=(W\partial_x)^3 W.
$$
Write $C=u T$. Then with $\delta_u=u\partial_u$ the actual
equation is
$$
 T+2u v(3+\delta_u)\big(v(1+\delta_u)T\big)
       =v(1+\delta_u)\big(v(1+\delta_u)v\big).                \tag{2}
$$
It has integral coefficients after the same scaling, since $2u$
costs a positive power of $2$. In ordinary coordinates $T\equiv1$
modulo two.

For $m\in\mathbb Z_2$ put
$$
 H=-\frac{G}{v\zeta' y^2}=\sum H_j y^j,\qquad
 J=f(m)\sum_{j\ne0}H_j\,\frac{y^j-1}{j}.
$$
We have $U\,d\log x=H\,d\log y$, $H_0=R(m)$ and the exponential
in the moving-exponent formula splits formally at $\zeta=0$ as
$y^{\Lambda(m)}\exp J$. The residue is unchanged: in the old variable
$z$ of [the radius proof](radius.md),
$\zeta=W a(W)\equiv z\bmod2$. The new $y$ is the old $y$ times
a unit congruent to 1 modulo two in the completed Laurent ring.
Substitution is invertible by lifting one digit at a time, and
residues agree by the logarithmic derivative argument.

Define
$$
 T_m(y)=a(u)^m\frac{T}{v\zeta'}
       (1-2m(m+1)U)\exp J=\sum_{l\in\mathbb Z} t_l(m)y^l.       \tag{3}
$$
The power of $a$ uses its congruence to 1 modulo two. For a
positive integer $m$, the change of coordinate in
[the static-seed identity, §2](../hamming/dyadic.md) now gives
$$
 \begin{aligned}
 S_m
 &= [\zeta^{m-1}]\,y^{-m-1+\Lambda(m)}T_m(y)\\
 &=\sum_{l\in\mathbb Z} t_l(m)\binom{b-1-l}{m-1}.             \tag{4}
 \end{aligned}
$$
Indeed the seed in the coefficient residue for $x$ is
$C(1-2m(m+1)U)$ and $d\log x=d\zeta/(u y v\zeta')$.
For the smallest valuations of $m(m+1)$ the splitting of the
exponential needs justification. We provide it next.

## 3. Uniform Laurent estimates, including odd inputs

For a Laurent series use the two minima of $\nu(c_l)-3l/4$
and $\nu(c_l)+l/2$ over coefficients $c_l$. Assertions at
the endpoints of these weights are coefficient bounds. One
can first take strict interior weights. Products respect
the lower bounds by the triangle inequality.

Under the first weight, $u$ has bound $-3/4$, and
$a,v,\zeta',T$ and reciprocals of the unit series have bound 0.
These assertions follow by the scaling above followed by
$\zeta=1-y$. The operator $D=-u v\zeta' y\partial_y$ costs
at most $3/4$. Under the second weight the same functions
are integral and $D$ costs nothing. As $K=u/y^2$ its two
bounds are $3/4,-1$. The iteration (1) of the radius proof gives
$G$ of bounds $0,0$. Indeed the lowest first bound for an
added term is $1+3/4-2(3/4)=1/4$; for the second, each added
factor of $U$ beyond the first has a factor $f$ of valuation
at least two. In ordinary coefficient norm the iteration
is contracting by a factor at least two. Thus the bounds
hold for the limit. In particular
$$
 \nu(H_l)\ge\max(3l/4+3/2,-l/2-1),\qquad
 \nu([y^l]U)\ge\max(3l/4+3/4,-l/2-1).                          \tag{5}
$$
All series so far have integral coefficients and all parameter
differences gain at least $\nu(m-m')$. For $G-1$, its differences
gain one more digit by (1) of the radius proof. This also applies
to $H$.

We record the precise estimates needed from (3):
$$
 \begin{gathered}
 T_m\equiv1\bmod2,\qquad
 \nu(t_l)\ge\tau l\quad(l>0),\\
 \nu(t_{-1}),\nu(t_{-2})\ge1,\qquad
 \nu(t_{-l})\ge1+l/8\quad(l\ge3),\\
 \nu(t_l(m)-t_l(m'))\ge \nu(m-m')\qquad(l\in\mathbb Z).        \tag{6}
 \end{gathered}
$$
When $f(m)=0$ take $\tau=3/4$.

For the positive weight $\tau$, each positive coefficient of $J$
has weighted valuation at least one. For $4\mid l$ use
$d+2-\nu(l)+l/2^{d+2}\ge1$, using
$2^n\ge n+1$ for all integers $n$. For $4\nmid l$
the bound is immediate from (5). Negative powers and the constant
are integral of positive valuation. For $d\ge3$ the negative
weight $1/8$ also leaves at least one digit on $J$ by
$d+\lceil l/2\rceil-1-\nu(l)-l/8\ge1$ for $l>0$.
Using $\nu(h!)\le h-1$, the exponential minus one retains one
digit at each of these weights. All statements about formal
exponentials here use the series at $y=1$ with constant exponent
zero, or convergence after the following factorization.

### The boundary case $d=2$

This is $m\equiv1\bmod4$. Only $l=2,4$ can violate the negative
weighted estimate for $J_{-l}$. Indeed for $l\ge8$ use
$1+3l/8-\log_2 l\ge1$, and for the other values use (5).
At $y=0$ the static factors are units and $D$ has the form
$(1+O(y))y\partial_y$ since $\zeta'(u)=-1/(u v)$ there.
It follows that $H_{-2}$ is odd and $H_{-4}\equiv2\bmod4$.
For the latter statement $G_{-2}\equiv2\bmod4$ follows from
the first added term of (1) of the radius proof: the $-2$
coefficient of $D^j K$ is even for $j=1,2$, and $M\equiv0\bmod4$.
No lower exponent of $G$ contributes modulo four since
$G\equiv1\bmod2$ and the first iterate already agrees modulo four.
Thus $J_{-2}$ and $J_{-4}$ both have valuation one.

Put $c_*=J_{-2}$ and
$$
 H_*(X)=\sum_{r\ge0}X^{2^r}/2^r,\qquad
 E_*(X)=\exp H_*(X)=\prod_{2\nmid n}(1-X^n)^{-\mu(n)/n}
          \in1+X\mathbb Z_2[[X]],
$$
where $\mu(n)$ is the Möbius function. The product follows by
taking logarithms. Remove
$H_*(c_* y^{-2})-H_*(c_*)$ from $J$. At exponent $-4$ the
remaining coefficient has valuation at least two. At exponent
$-2^{r+1}$ for $r\ge2$ the removed term has valuation
$2^r-r\ge1+2^{r+1}/8$. The constant of the remainder has
valuation at least two since its coefficients sum to zero.
The exponential of the remainder now converges, with the
stated weighted estimates. Multiply by
$E_*(c_*y^{-2})/E_*(c_*)$, whose coefficient at $-2h$ has
valuation at least $h$. This proves the bounds on $\exp J$
including the possible single digit at $-2$. Multiplication
by the other factors of (3) preserves (6): the static factors
have no negative powers, and $2m(m+1)U$ has negative-coefficient
bounds $1+\lceil l/2\rceil$ for $l>0$. For example a product
of the exceptional $-2$ term with a negative power of the
other factors has at least the extra digit needed for $l\ge3$.
The splitting of the exponential is also valid formally at
$\zeta=0$, by equality of logarithmic derivatives and value one
there. Formula (4) is therefore valid without a lower cutoff
on $a$.

For the last assertion of (6), if $h=\nu(m-m')\ge2$ then
$J(m)-J(m')$ has ordinary valuation at least $h$. To see the
effect of division by $l$, apply (5) first to the $f$ difference,
which has valuation at least $h+1$. For the $H$ difference one
can use the same weighted estimates with a gain of $h$ on
parameter differences: the iteration preserves these with that
gain because $f(m)-f(m')$ gains at least $h+1$, and any term
using this difference under the negative weight includes the
outer factor two. Concretely each difference of $U$ has bounds
$h+3/4,h-1$, and those of $H$ have bounds $h+3/2,h-1$.
The loss on integrating (5) is at most one digit overall.
Exponentiating the difference recovers the claim. For $h=1$
use the reductions modulo two directly. The static power is
also Lipschitz, by repeated squaring of a series congruent to
1. This completes (6).

## 4. Two partial fractions

For every integer $i>0$ let
$$
 B_i^\pm(m)=\sum_{r\ge0} t_{\pm(i+r)}(m)\binom{m+r-1}{r}.
$$
These series converge on $\mathbb Z_2$ and are even. For
$1\le i\le m-1$ use the following identity, with both sets
of fractions summed over this range:
$$
 \boxed{\displaystyle
 \frac{S_m}{B_m}=T_m(1)+
 \sum_i i\binom{m-1}{i}
 \left\{\frac{(-1)^{i-1}B_i^-(m)}{s+i}
       +\frac{(-1)^i B_i^+(m)}{b-i}\right\}.}                \tag{7}
$$
When $B_m=0$ first multiply through by $B_m$ and cancel
the indicated linear factors, then evaluate. To verify the formula,
hold the $t_l$ fixed and use $s$ as an independent variable in
the binomials of (4). The shifted ratio for $l=-h<0$ is
$\prod_{i=1}^{m-1}(s+i+h)/(s+i)$. Its residue at $-i$ is zero
for $h<i$, and otherwise is
$(-1)^{i-1}i\binom{m-1}i\binom{m+h-i-1}{h-i}$.
A positive shift gives the other residue by reflection
$s\mapsto -m-s$. The constant term at infinity is one.
This proves (7) by convergence of the coefficient sums.

Each $B_i^-$ is 1-Lipschitz. Indeed the binomial difference
at step $r\ge1$ loses at most $\lfloor\log_2 r\rfloor$
digits, by Vandermonde's identity and
$\binom{z}{l}=(z/l)\binom{z-1}{l-1}$.
The factor $t_{-(i+r)}$ pays for this loss in (6):
$\lceil1+(r+1)/8\rceil\ge\lfloor\log_2 r\rfloor$
for $r\ge2$, which follows by testing the powers of two.
The other difference is covered by the last line of (6).

## 5. The invariant subspace

The map $m\mapsto s(m)=m-\Lambda(m)$ is a bijective isometry of
$\mathbb Z_2$ since $\Lambda$ increases the valuation of differences
by at least three. This follows from the integral coefficient
bounds in [the radius proof](radius.md). For **every** integer
$i$ let $m_i$ be the unique point with $s(m_i)=-i$. We prove
$$
                         B_i^-(m_i)=0\qquad(i\ge1).            \tag{8}
$$
When $i=1$, $m_i=-1$ and both the exponent $J$ and the
multiplier $2m(m+1)$ vanish. Only nonnegative powers of $y$
remain in (3). This covers the exceptional index separately.

Work on the branch at $y=0$ where $x=u y$ and $u$ is a unit.
The two coordinates are interchangeable in
$\mathcal S=\varprojlim_n(\mathbb Z/2^n)((x))$.
At this end $D=x\partial_x$ is diagonal. Consider the **fixed**
operator
$$
              P=D-f(-D)K,\qquad PZ=DZ-f(-D)(KZ).
$$
It preserves $x^2\mathbb Z_2[[x]]$: $K=u^3/x^2$ has pole order
two and $f(-D)$ kills degrees zero and one. This is the
constraint on the actual generation rule used here.

For each $i\in\mathbb Z$, at $m=m_i$ define
$$
 A_i=y^i u^{-m_i}\exp J,\qquad Z_i=G A_i.
$$
Powers of a power series unit use the ordinary 2-adic power of
its odd constant and the binomial series in its strictly positive
part. We have $D\log A_i=M-m_i$, since $i+m_i=\Lambda(m_i)$.
Conjugate (1) of [the radius proof](radius.md) to obtain
$$
 Z_i=A_i+\phi_{m_i}(D+m_i)(K Z_i),\qquad P Z_i=-m_i Z_i,       \tag{9}
$$
where $\phi_m(d)=-2(3m^2+2m-(3m+1)d+d^2)$.
Indeed $(D+m_i)A_i=f(m_i)KZ_i$ and
$f(m)+d\phi_m(d)=f(m-d)$.

**Isolation of one column.** The map sending $x^j$ to $Z_j$
is invertible on $\mathcal S$. At fixed precision the support
of $Z_j=x^j u^{-j-m_j}G\exp J$ is bounded below by $j-C$
with $C$ independent of $j$, by (5)–(6) and the proof there.
Consequently each output coefficient at that precision is a
finite sum. Modulo two the map is triangular with diagonal one.
It is therefore invertible modulo two on Laurent series bounded
below, and successive lifting gives the inverse on $\mathcal S$.
In particular for $i\ge2$ write
$x^i=\sum_{j\in\mathbb Z}c_j Z_j$ with $c_i$ odd and
$c_j\to0$ 2-adically as $j\to-\infty$.

Let $b_r$ be bit $r$ of $-m_i$, starting at zero. The polynomials
$$
 q_h(d)=\prod_{r=0}^{h-1}
   \left(1-\left(\binom d{2^r}-b_r\right)^{2^h}\right)
$$
are integral-valued on $\mathbb Z_2$ and converge pointwise to
the indicator of $-m_i$. In fact $\binom d{2^r}\bmod2$ is bit
$r$ by the binomial theorem and continuity. At a mismatched bit
an odd number to power $2^h$ tends to one, while at the target
all powered terms vanish uniformly. Apply $q_h(P)$ to $x^i$.
For each fixed polynomial the operation is legitimate after
clearing its finite denominators. On the eigenvector side the
multipliers $q_h(-m_j)$ are integral, so the same finite set of
columns suffices at every $h$ for a fixed output coefficient and
precision. Thus the limit is $c_i Z_i$ coefficientwise. The
invariance above, also over $\mathbb Q_2$, proves
$$
                       Z_i\in x^2\mathbb Z_2[[x]]\quad(i\ge2).
$$
No completeness assumption about eigenvectors of a real or complex
operator enters this argument.

Finally the same algebra as in the static-seed identity gives
$$
 A_i(1-2m_i(m_i+1)U)
       =Z_i+2(-D)(m_i+1-D)(K Z_i).
$$
The right side is regular at this end. Since $C$ is also regular,
we need the constant coefficient to vanish. This holds because
$Z_i$ has order at least two and the other term has a factor $D$
acting on a regular series. Hence
$$
 \begin{aligned}
 B_i^-(m_i)
 &= [y^{-i}](1-y)^{-m_i}T_{m_i}(y)\\
 &= -\operatorname{Res}_{x}
       C A_i(1-2m_i(m_i+1)U)\,d\log x=0 .
 \end{aligned}
$$
The minus sign is from $dy=-d\zeta$, and
$a^{m_i}(1-y)^{-m_i}=u^{-m_i}$ on this branch. This proves (8).

## 6. What can still fail

By (8), isometry and the Lipschitz bound,
$\nu(B_i^-(m))\ge\nu(s+i)$. The entire lower-end summand
in (7) is even. If $i$ is even or $m$ is odd use
$i\binom{m-1}{i}=(m-1)\binom{m-2}{i-1}$. Otherwise $s+i$
is odd and $B_i^-$ is even. The term $T_m(1)$ is odd. For a failure
there must therefore be some $i$ such that
$$
 \nu(b-i)\ge
 \nu\left(i\binom{m-1}{i}\right)+\nu(B_i^+(m))
 \ \ge\ \nu\left(i\binom{m-1}{i}\right)+\lceil\tau i\rceil . \tag{10}
$$
If a denominator vanishes the last inequality for that denominator
is automatic. The integer $i$ is even since $b$ is even. For every
positive even $i$, $\nu(i)+\lceil11i/16\rceil>\log_2(i+2)$
(check $2,4$ and use monotonicity of $11i/16-\log_2(i+2)$
thereafter). Thus $\nu(i-2\delta)=\nu(b-2\delta)=a+1$.
Writing $i=2Qj+2\delta$ gives (1), including the restriction
$2j<k$. This proves the theorem.

In particular at an exact resonance $b=i$ the test $S_m=0$
reduces to $B_i^+(m)=0$ since the zero of $B_m$ as a function of
$b$ is simple and the coincident lower residue vanishes.
A near resonance can also produce cancellation. Neither
possibility is ruled out by just the invariant subspace.

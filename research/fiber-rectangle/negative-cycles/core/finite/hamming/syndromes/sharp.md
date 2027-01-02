# Positive Laurent shifts and fixed poles

Yuta Shibahara (corcondor) originated and led this information-theoretic investigation. ChatGPT derived and checked this follow-up proof proposal. It is unrefereed. We obtain a reduced digit formula, necessary conditions for a zero, and separation of putative zeros. The last isolated integer-zero obstruction remains.

**Normalization.** The denominator here is $S-a$. For the denominator $N-d$ in [the polynomial proof](poles.md) take $d=2a-1$. Thus $2\rho_a^{\rm here}=\rho_{2a-1}^{\rm polynomial}$. For the continuation using these constants, see [the disk argument](disks.md).

## 1. Summary

Use [the Japanese manuscript](Syndromes_JA.pdf), equations (7)–(10), and [the second-branch lemma](branch.md). Write $v=v_2$, $v(0)=\infty$. For $m\ge1$ set

$$
r=m-1,\quad S=m-\lambda(m)/2,\quad T=m-\lambda(m),\quad
N=r+T=2S-1,\qquad b_i=\binom{N-i}r.
$$

Thus $c_m=\sum_i M_i(m)b_i$. The argument of $S,T,N,M_i$ may also vary over $\mathbb Z_2$. Both $S$ and $T$ are the identity plus an even integral restricted series and are isometric bijections. Write $h=v(b_0)$ and $g=s(r\mathbin{\&}T)$ with $s$ the number of 1 bits.

**Digit theorem.** At any positive integer depth and any $q\ge1$,

$$
\boxed{\qquad c_m\equiv
\sum_{-4q-8<i<4q+16} M_i(m)b_i\pmod {2^{g+q}}.\qquad} \tag{1}
$$

This reduces the number of shifted binomials in the [digit formula](window.md) to $8q+23$. No pole or exceptional carry hypothesis is needed here.

**Fixed-pole theorem.** There exist constants $\rho_a\in\mathbb Z_2$ for $a\ge1$ depending only on the differential recurrence, and odd-valued functions $U_D(x)$ analytic on the four residue classes modulo 4. For every nonnegative integer $D$ and every $1\le m\le 2D+2$ with $S(m)\notin\{1,\ldots,D\}$,

$$
\boxed{\quad \frac{c_m}{b_0}=U_D(m)+\sum_{a=1}^{D}\frac{\rho_a}{S(m)-a}.\quad} \tag{2}
$$

In the coordinate $(x-x_0)/4$ the functions $U_D$ are restricted series with integral coefficients, uniformly in $D$. The pole strengths $q_a=v(\rho_a)$ satisfy

$$
q_a\ge B_{2a},\qquad B_i=\min\left(\left\lceil\frac{i+1}{2}\right\rceil,
1+\left\lceil\frac{7i}{16}\right\rceil\right)\quad (i\ge1).
$$

In particular $q_a\ge5$ for all $a$, using also the first entries of the following table. Let $x_a=S^{-1}(a)$. The last column describes the exact congruence for $v(S(m)-a)=q_a$.

| $a$ | $x_a$ modulo $2^{22}$ | $q_a$ | $m$ modulo $2^{q_a+1}$ |
|---:|---:|---:|---:|
| 1 | 1509385 | 5 | 41 |
| 2 | 3348210 | 6 | 50 |
| 3 | 1093011 | 12 | 7571 |
| 4 | 2913860 | 11 | 3652 |
| 5 | 3430493 | 10 | 1117 |
| 6 | 381878 | 13 | 13238 |
| 7 | 1867815 | 17 | 163879 |

These are exact local coefficients, not a search for integer zeros. The case $b_0=0$ is addressed in §5.

## 2. A sharper Laurent bound

Take any parameter disk $m=m_0+4u$. In this section all valuation estimates are on all coefficients of the restricted series in $u$ (Gauss valuations). The [manuscript](Syndromes_JA.tex) bounds the exponents of $H,U$ modulo $2^{k+1}$ by $[-2k-2,5k-2]$ and $[-2k-2,5k-1]$. The proof works coefficientwise, since $F=2m^2(m+1)$ and the polynomial coefficients of $\phi$ are even. On these disks $4\mid F$. We strengthen the upper exponents by a scaling argument.

Adjoin $\pi$ with $\pi^2=2$ and put $t=\pi z$, $Y=\pi W$, $d=1-\pi t$. Temporarily use a prime for $\partial_t$. The iteration for $W=x+W^2W_x-2xW(WW_x)_x$ takes the form

$$
\pi(Y_{\rm new}-t)=
\frac{Y^2Y'-t^2+\pi\left[t^3-(\pi t-t^2)Y E'\right]}{d},
\qquad E=YY'/d.
$$

Starting at $Y=t$, it preserves $Y\equiv t\pmod\pi$ in the integral power series ring. Indeed a coefficient of $t^i$ in $Y$ has $\pi$-valuation of parity $1-i$ if nonzero. Consequently $Y'-1\equiv0\pmod{\pi^2}$, since each even index contributes an even multiplier. Also $Y^2-t^2\equiv0\pmod{\pi^2}$ and $E'\equiv1\pmod\pi$. The bracket is zero modulo $\pi$, giving the claim. The iteration converges degree by degree in $z$ by triangularity. Thus $w=W/z=Y/t\equiv1\pmod\pi$ after scaling. The operator $W\partial_x=Yd^{-1}\partial_t$ preserves this leading form on series congruent to $t$ modulo $\pi$. The correction $2\partial_x W^3\partial_x=\pi d^{-1}\partial_t Y^3 d^{-1}\partial_t$ is divisible by $\pi$ (products here denote operator composition). Thus $\pi f$ and $\pi C$ are both congruent to $t$ modulo $\pi$, and $A=(1-2z)C/z\equiv1\pmod\pi$.

Pass to $\xi=\pi y=\pi-t$. Substitution is valid coefficientwise because the constant translation is a multiple of $\pi$. We allow Laurent series in $\xi$ with bounded coefficients tending to zero at the negative end. Now

$$
K=\pi(\pi-\xi)w^3\xi^{-2},\qquad D_x=x\partial_x=-\pi^{-1}(\pi-\xi)\xi d^{-1}\partial_\xi.
$$

In the recurrence $U=KG,\ G=1+\phi(D_x+FU)U$, iteration starting from $G=1$ preserves $U\equiv0$, $G\equiv1$ modulo $\pi$: two derivatives cost at most two factors of $\pi$, absorbed by the outside 2 in $\phi$. The same estimate gains at least one factor of $\pi$ on differences of successive $G$'s because of $K$. These bounds thus pass to the fixed point. The Laurent coefficients agree with the original iteration, since scaling is coefficientwise and the series products converge coefficientwise in both coordinates. In particular

$$
H=-(1-2z)w^3G\,\pi^2\xi^{-2}
\equiv -\pi^2\xi^{-2}\pmod{\pi^3}.
$$

Returning to $y$, $v(H_i)\ge(i+3)/2$ for $i>0$.

Use $J=FI-\log(1+2Q)$ for $m\equiv1\bmod4$, with $Q=y^{-2}-1$, and $J=FI$ otherwise. We have $4\mid J$ on the entire disk as a Gauss bound: $2I$ is integral before specialization, and $(F/2)(2I)$ changes by a multiple of four on $m=m_0+4u$. For $i>0$ the correction has no contribution. If $i$ is even then

$$
v(J_i)\ge i/2+4-v(i)\ge1+7i/16
$$

since $v(i)-3\le i/16$ (check powers of two); for odd $i$ the same last bound is immediate. At $i=-l<0$ the original lower exponent estimate gives $v((FI)_{-l})\ge1+l/2-v(l)$. The logarithmic correction has valuation at least $l/4$ there. Together with $4\mid J$ these give $v(J_{-l})\ge1+l/8$: for $l\le8$ use divisibility by four, and for $l>8$ use $v(l)\le3l/8$.

Thus $\exp J-1$ retains both bounds $1+7i/16$ and $1-i/8$ by $v(n!)\le n-1$. The remaining factor

$$
A(1-2m(m+1)U)\times
\begin{cases}1+2Q & m\equiv1\pmod4,\\1&\text{otherwise}\end{cases}
$$

is congruent to 1 modulo $\pi$ in the scaled ring. At positive $i$ this gives valuation at least $(i+1)/2$. At negative $-l$ its valuation is at least $l/8$ by the original lower exponent estimate on $U$ and $4\mid 2m(m+1)$; $A$ has no negative exponents. Therefore

$$
\boxed{v_{\rm Gauss}(M_i)\ge B_i\ (i>0),\qquad
v_{\rm Gauss}(M_{-l})\ge l/8\ (l>0).} \tag{3}
$$

For the positive estimate in the product with $\exp J-1$, the remaining factor at every index $j$ has valuation at least $7j/16$, so convolution costs nothing.

## 3. Negative shifts are regular even as the depth varies

In the same parameter disk put

$$
E_l(x)=M_{-l}(x)\frac{\binom{N(x)+l}l}{\binom{T(x)+l}l},\qquad l\ge1.
$$

All apparent singularities are removable. Indeed each vanishing factor $T(x)+p$, $1\le p\le l$, has a unique simple root, and there $M_{-l}$ vanishes by [the second-branch lemma (B)](branch.md). More precisely on $x=x_0+4u$ the Gauss valuation of $T(x)+p$ is $\min(v(T(x_0)+p),2)$. On dividing out this power of two, the factor is a unit when the minimum is less than 2. Otherwise it is a unit times $u-u_p$, with $u_p$ the root in this disk: after dividing by 4 the linear coefficient is odd and the higher coefficients even. Division by $u-u_p$ follows from the integral divided difference of a restricted series. The same description holds for $N(x)+p$ with cutoff 3, since $N=2S-1$. Gauss valuations add under products by reduction modulo two.

The difference between the numerator and denominator binomial Gauss valuations is at least $\lfloor l/8\rfloor-1$. Count the factors divisible by $2^j$ for $j\le2$ in both lists. At $j=1$ the numerator has $\lceil l/2\rceil$ even entries since $N$ is odd. At $j=2$ it loses at most one compared to the denominator. At $j=3$ only the numerator counts, gaining at least $\lfloor l/8\rfloor$. Hence

$$
v_{\rm Gauss}(E_l)\ge l/8+\lfloor l/8\rfloor-1\ge l/4-2.
$$

Even for $1\le l\le7$ the bound is strictly greater than $-1$, so the integral valuation is nonnegative. In particular $\sum_l E_l$ is analytic on each disk. Every $E_l$ is even-valued by [§5 of that lemma](branch.md), applied first to the multiplier with the binomial $\binom{T+l}l$, then by continuity at its roots. Since $b_0 E_l=M_{-l}b_{-l}$ (also at removable singularities by continuity, using the scalar factor $M_{-l}/\binom{T+l}l$), the part $l\ge4q+8$ in (1) vanishes to the required precision. For $i\ge4q+16$, subtraction of each set bit of $i$ from $T$ clears at most one common bit with $r$. Hence $v(b_i)\ge g-s(i)$ and $v(M_i b_i)\ge g+7i/16-s(i)\ge g+q$. Here $s(i)\le\log_2(i+1)\le3i/16+4$ for $i\ge20$. This proves (1).

## 4. A partial fraction identity with fixed residues

First suppose $N$ is not a root of $b_0$. The rational function in a formal variable $X$ given by $\binom{X-j}r/\binom Xr$ has constant part 1 and possible simple poles at $d=0,\ldots,\min(j,r)-1$. Its partial fraction at $d$ is

$$
\frac{(-1)^{d+1}r\binom{r-1}d\binom{r+j-d-1}{j-d-1}}{X-d}
$$

by evaluating the numerator and the derivative of the denominator there. For $r=0$ the ratio is identically 1. Define

$$
J_d(x)=\sum_{j\ge0}M_{d+1+j}(x)\binom{x-1+j}{j},
\qquad
A_d(x)=(-1)^{d+1}(d+1)\binom{x-1}{d+1}J_d(x).
$$

Here $J_d$ denotes a tail transform, independent of the earlier notation for the exponential correction in §2. For integer depth $m$ the residue at every $d\ge r$ vanishes. We now have

$$
c_m/b_0=M_0+\sum_{i>0} M_i+\sum_{l>0}E_l
+\sum_{0\le d< r}\frac{A_d(m)}{N(m)-d}.                 \tag{4}
$$

For a binomial in $x$ of order $j$, formed from $j$ consecutive translates with integral shifts, its Gauss valuation on a disk $x=x_0+4u$ is at least $-\lfloor j/4\rfloor$. Indeed the contributions at levels 1 and 2 cover those in $j!$, and $\sum_{k\ge3}\lfloor j/2^k\rfloor\le\lfloor j/4\rfloor$. Because $B_{i+4}\ge B_i+1$, we have $v_{\rm Gauss}(J_d)\ge B_{d+1}$. The terms tend to zero in Gauss norm by the stronger linear slope $7/16>1/4$. For odd $d=2a-1$,

$$
v_{\rm Gauss}(A_d)\ge B_{2a}+v(2a)-\lfloor a/2\rfloor\ge3.
$$

For the last inequality check $a=1,2,3,4$ directly and use $B_{2a}\ge7a/8+1/2$ thereafter. At ordinary two-adic points $v(A_d)\ge B_{2a}+1$ by integrality of the binomial.

Set $\rho_a=A_{2a-1}(x_a)/2$ with $S(x_a)=a$. For odd $d=2a-1$ split

$$
\frac{A_d(x)}{N(x)-d}
=\frac{\rho_a}{S(x)-a}+\frac{A_d(x)-A_d(x_a)}{N(x)-d}.
$$

The last term is analytic and Gauss-integral on every disk modulo 4. Indeed the denominator has Gauss valuation at most 3. In a disk containing $x_a$ its simple linear factor cancels, as in §3.

It is also **even-valued**. To prove this write $e=v(x-x_a)$ for $x\ne x_a$. For positive indices the variation in [the proof of (C)](branch.md) gives $v(M_i(x)-M_i(x_a))\ge e+1$ for **all** $i>0$: the possible leading terms $Q$ and $Q+Q^2$ have no positive powers. For $e=0$ use $M\equiv1\bmod2$. The variation of a binomial of order $j\ge1$ between the same points has valuation at least $e-\lfloor\log_2 j\rfloor$ by Vandermonde convolution. Consequently $v(J_d(x)-J_d(x_a))\ge e+1$ since $B_{d+1+j}\ge1+\lfloor\log_2 j\rfloor$ for $d\ge1$. The prefactor of $J_d$ equals $(-1)^{d+1}(x-1)\binom{x-2}d$ and is even at both arguments because $d$ is odd. Its variation has valuation at least $e-\lfloor\log_2 d\rfloor$. As $B_{d+1}\ge2+\lfloor\log_2 d\rfloor$ for odd $d\ge1$, the numerator difference has valuation at least $e+2$. The two elementary bounds on $B$ follow by checking at $1,3,5,9$ for odd $d$ (at $d=1$ use $B_2=2$), or at powers of two for $j$, and the linear slope thereafter. Since $v(N(x)-d)=e+1$, evenness follows, including $x_a$ by continuity.

For even $d$ the denominator is a unit and the term is even-valued with Gauss valuation at least $B_{d+1}-\lfloor(d+1)/4\rfloor\ge1$. For fixed $D$ extend (4) through $d=2D$ using the zero residues at indices $d\ge r$. Only the odd $d$ produce the fixed poles; put all other terms, including the analytic remainders, into $U_D$. Formula (2), Gauss integrality and oddness follow.

The [finite check](sharp.py) produces the [table](sharp.txt). Iteration of $x\mapsto a+x^2(x+1)R(x)$ is a strict contraction, so stabilizing modulo $2^{22}$ determines $x_a$ to that precision. The variation bounds just proved suffice for $J_d,A_d$ there, and [the Laurent computation](check_decoder.py) is used only for its coefficient routine with guard bits as in [§4](decoder.md). The script checks the fixed-point congruence separately.

## 5. Which poles can support a zero?

For an individual depth $m$ use $D=\lfloor(m-1)/2\rfloor$. Then $S(m)=a\in\{1,\ldots,D\}$ is exactly the case $b_0=0$, since $N$ is odd. If this occurs, the negative shifts vanish by the second-branch lemma and

$$
c_m=(-1)^r J_{2a-1}(m).
$$

Indeed $b_i=0$ for $0\le i\le2a-1$, and $b_{2a+j}=(-1)^r\binom{r+j}{j}$. The prefactor of $J_{2a-1}$ in $A_{2a-1}(m)$ is nonzero as $m\ge 2a+1$. Therefore a zero in this case requires $\rho_a=0$ exactly. In particular it cannot occur for the first seven pole indices, by §1.

Otherwise set $e_a=v(S(m)-a)=v(m-x_a)$, $w_a=q_a-e_a$. Include the regular term with weight zero. If $w$ is the minimum of these weights and the number of terms at that minimum is odd, then

$$
v(c_m)=h+w.
$$

This follows by dividing (2) by $2^w$ and reducing modulo two. In particular any zero must meet at least one of the following necessary conditions:

1. A pole ties the regular term, so $m\equiv x_a+2^{q_a}\pmod{2^{q_a+1}}$ for some finite $q_a$.
2. Two distinct indices $a< b$ share the same strictly negative minimum, with $e_a=q_a+t$, $e_b=q_b+t$ for some $t\ge1$.

Even reaching $w_a\le0$ at two indices $a< b$ forces

$$
b-a\ge 2^{\min(e_a,e_b)}\ge2^{B_{2a}}.
$$

At a negative tie this improves to $b-a\ge2^{B_{2a}+t}$. Thus it is the **indices of competing positive poles** that must separate at least exponentially, regardless of the number of carries. Since $B_{2a}\ge 7a/8+1/2$, the number of such candidates at a depth is bounded by a constant plus the number of repeated binary logarithms needed to reach 2 from $m$.

## 6. Separation even when the dominant values cancel

Fix $D$ as in (2), common to an interval $1\le m\le2D+2$. Exclude exact pole arguments $S(m)\in\{1,\ldots,D\}$. For each finite $q_a$ define the derivative weight

$$
p_a(m)=q_a-2v(m-x_a).
$$

**At most one zero in this interval can have a given index $a$ as its unique minimizer of $p_b(m)$.** This statement allows ties among the original minimum weights $w_b$.

Indeed a zero must have some $e_b\ge q_b\ge5$, whence the minimal derivative weight is at most $-5$. Suppose two distinct zeros $m,n$ share the same unique minimizer $a$. They belong to the same disk modulo 4 since both are within $2^{-5}$ of $x_a$. Put $k=v(m-n)$. By Gauss integrality the regular terms in (2) differ by a value of valuation at least $k-2$. The difference at a pole of finite strength $q_b$ has valuation exactly

$$
k+q_b-v(m-x_b)-v(n-x_b)=k+\tfrac12(p_b(m)+p_b(n)).
$$

The unique least term occurs at $a$ and lies strictly below $k-2$. Hence the difference of the two right hand sides cannot vanish. This contradiction proves the assertion.

If two distinct indices $a< b$ minimize the derivative weights of a zero, they have $p_a=p_b\le-5$, forcing $q_a\equiv q_b\bmod2$ and $b-a\ge2^{\lceil(B_{2a}+5)/2\rceil}$. There is no claim here that all derivative ties can be removed.

**Scope.** The partial fractions combine every positive shift, including arbitrarily high ones, into fixed residues and an odd regular term. The first seven poles are provably genuine. The argument does not rule out an isolated integer satisfying the full cancellation equation, simultaneous derivative ties, or an exact zero residue at a later pole. In particular a congruence from the table is not a certificate of vanishing.

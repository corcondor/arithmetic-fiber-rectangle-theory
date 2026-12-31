# Simultaneous curvature tests on quartic shifts

Yuta Shibahara proposed combining the cubic, the elliptic invariant and the conditions on the curvature. Argument developed by ChatGPT. Unrefereed. This is a necessary condition on any sufficiently large individual zero, including either hypothetical nonnegative integral root. It does not assume an infinite sequence of zeros.

## 1. The two sets of shifts

Write $L_m=L_m(1)$ and put
$$
 C=235224,\quad J(n)=j'_n(0)=C(n+1)^2/n,\qquad
 E_n:\ y^2=x^3-(3n/2)x .
$$
These are the derivative in the deformation variable and the smooth special fiber after the base change in [the cubic construction](../zetabridge/cubic.md). In particular $J(n)$ is not the invariant of $E_n$, which is 1728. For $m$ sufficiently large write
$$
\begin{gathered}
 L=\log m,\qquad T=\log L,\qquad B=\sqrt{T\log T},
 \qquad X=\lfloor e^B\rfloor,\qquad R=\lfloor L e^{-14B}\rfloor,\\
 \Lambda(j)=\operatorname{lcm}(1,\ldots,j),\quad
 k=\max\{j\ge1:\ \log\Lambda(j)\le(T-20B)/s\},\quad A=\Lambda(k).
\end{gathered}
$$
Use either of the following conventions, with $m_0$ the representative of $m\bmod A$ in $[1,A]$, and $1\le i\le X$.

* **Linear.** Set $s=1$ and take $u_i=m_0+A i$.
* **Quartic.** Set $s=5$. Choose **any** positive integer $D\le A e^B$ congruent to $m\bmod A$. Take $u_i=D(1+A i)^4$.

Thus $u_i\equiv m\bmod A$, and $1<u_i\le R$ in both cases. Indeed $u_i\le 2A e^B$ in the first case and $u_i\le16 A^5 e^{5B}$ in the second. By the prime number theorem in the form $\log\Lambda(j)\sim j$, we have $k\sim T/s$. Only $k\asymp T$ is needed for the proof, which also follows from [the elementary estimates](../zetabridge/shifts.md). In particular $X>3k+1$ and $49\mid A$ for sufficiently large $m$.

**Theorem.** Suppose $L_m=0$. For a shift $u=u_i$ let $\mathcal P_u$ consist of the primes $p>X$ dividing $m-u$ with
$$
 p\nmid u(u-1)(u+1),\qquad
 \delta_1(p,r_p)=\cdots=\delta_k(p,r_p)=0,\qquad
 r_p=u\bmod p\in[2,p-2].
$$
In the quartic case impose also $p\nmid D+1$. Here the discrepancies are the ordinary ones in [the cyclic determinant](../zetabridge/frobenius.md). For each choice of shifts, all but $o(X)$ of the $X$ rows satisfy $L_u\ne0$ and
$$
 \boxed{
 \sum_{p\in\mathcal P_u\setminus S}
 \nu_p\big(J(m)-J(u)\big)\log p
 \ \ge\ L e^{-10 B}
 \quad\text{if }\sum_{p\in S}\log(64\log p)\le B/2 .
 } \tag{1}
$$
This holds simultaneously for all $S\subseteq\mathcal P_u$ of the indicated weight. The error in the number of rows is uniform in $D$. Every prime counted satisfies
$$
 \begin{aligned}
 \nu_p(J(m)-J(u))&=\nu_p(m-u),\\
 \operatorname{ord}_{z=0}\det\Psi_{r_p}&\ge (2k+3)p .
 \end{aligned} \tag{2}
$$
The first equality follows from $J(m)-J(u)=C(m-u)(mu-1)/(mu)$, using the exclusion of $u=1,-1,0\bmod p$ and $p>X>C$. The second is the [curvature order formula](../thirteenth/curvature.md). For the quartic shifts, the **same primes** also satisfy
$$
 E_m\simeq E_D\ \text{over }\mathbb F_p,\qquad
 J(m)/J(D)\in(\mathbb F_p^\times)^2\pmod p . \tag{3}
$$
Indeed $m\equiv D(1+A i)^4\bmod p$ with both factors nonzero. The change of variables from $E_D$ to $E_m$ multiplies $x,y$ by $(1+A i)^2,(1+A i)^3$. The ratio is the square of $(m+1)/((D+1)(1+A i)^2)$ modulo $p$.

These isomorphisms also hold over $\mathbb Q_p$. The equation $w_p^4=m/D$ has a unique lift congruent to $1+A i\bmod p$ by Hensel lifting. In fact
$$
 \nu_p(w_p-(1+A i))=\nu_p(m-u_i)=\nu_p(J(m)-J(u_i)),
$$
since the divided difference of fourth powers at these two units is a unit. The [coefficient estimate](polygon.md) gives simultaneous divisibility on the full deformation polynomial at these primes.

The linear case raises the forced length from any fixed fraction of $\log\log m$ to $(1+o(1))\log\log m$, at the cost of requiring fewer distinct primes than in [the fixed-fraction estimate](../zetabridge/logarithms.md). In the quartic case one obtains local isomorphisms with many globally distinct curves as detailed below.

## 2. Exact contact on the two isolated branches

Let $\nu=\nu_7$. In the two cases $m=r+49\kappa_r$, $r=13,29$, assume that $\kappa_r$ is a nonnegative integer. By [the two-variable theorem](../kernel/roots/README.md) this gives $L_m=0$. Every shift above is $u=r+49l$ with $0\le l<\kappa_r$. Hence $L_u\ne0$ without discarding any rows. Since $\nu(m^2-1)=1$ and $u\equiv m\bmod49$, the formula for $J(m)-J(u)$ gives
$$
 \begin{aligned}
 \nu(J(m)-J(u))&=1+\nu(m-u)=3+\nu(\kappa_r-l),\\
 \nu(L_u)&=\lfloor(u-1)/7\rfloor+\nu(u+1)-2+\nu(J(m)-J(u)),\\
 \nu(1-\tau_u)&=e_r-3+\nu(J(m)-J(u)).
 \end{aligned} \tag{4}
$$
Here $e_{13}=1,e_{29}=2$ and $\tau_u$ is the unique root of $L_u(t)$ in $1+7\mathbb Z_7$. In the quartic case $E_D\simeq E_m$ over $\mathbb Q_7$ as well, since $m/D\in1+49\mathbb Z_7$ has a fourth root by Hensel lifting at 1. Choosing the root $w_7$ congruent to $1+A i$ modulo 7 yields $\nu(w_7-(1+A i))=\nu(m-u_i)=\nu(J(m)-J(u_i))-1$. Thus (1), (2) and (4) apply to the very same differences of elliptic derivatives.

On the structural families, the correction $\nu(J(m)-J(u))-\nu(m-u)$ is exactly $-\nu(m)-\nu(u)$ for $7\mid m$, and $\nu(mu-1)\ge2$ for $49\mid m+1$. Neither statement imposes an extra restriction on the depth of the structural family. The local isomorphism over $\mathbb Q_7$ still holds on the second family. On the first, reduction to units would need additional hypotheses.

## 3. Prime factors outside the test

For a fixed list of shifts, omit all rows with $L_u=0$. There are $O((\log(2R))^9\log\log(3R))=o(X)$ of them by [the interval bound](../cusp/README.md). Alternatively no such deletion is needed on the isolated branches, or when $m$ is the least positive zero.

For each prime $p\le X$, remove one row attaining the largest $\nu_p(m-u)$ among the original nonzero rows. This removes at most $\pi(X)=o(X)$ rows. For every surviving row and each such prime,
$$
 p^{\nu_p(m-u)}\mid v-u
$$
for some distinct removed shift $v$. In particular the entire contribution of the small primes to $\log(m-u)$ is at most $\pi(X)\log R$. This bound works even for primes dividing the leading coefficient of the quartic.

Let $\mathcal S_u$ be the primes $p>X$ dividing $m-u$ and $u(u-1)(u+1)$ or, in the quartic case, dividing both $m-u$ and $D+1$. In particular
$$
 \#\mathcal S_u\le 4\log(R+1)/\log X=(4+o(1))T/B,\qquad p\le R+1 .
$$
Decompose
$$
 m-u=B_u\prod_{p\in\mathcal S_u\cup\mathcal P_u}p^{\nu_p(m-u)}.
$$
We claim $\log B_u=O(R\log R)$ uniformly.

Indeed for any prime $p>X$ remaining in $B_u$ some one of the first $k$ ordinary discrepancies is nonzero. The individual prime estimates in [the proof of (3) for shifted integers](../zetabridge/shifts.md) give
$$
 \nu_p(m-u)\le
 \begin{cases}
 \nu_p(L_u)+2 & (p\le R+1),\\
 \nu_p(L_u) & (p>R+1).
 \end{cases}
$$
The estimates apply separately to each pair $m,u$. Their hypotheses are $u<m$, $p>3k+1$, $j\mid m-u$ for the first nonzero discrepancy $j\le k$, $p\mid m-u$ and $p\nmid u(u+1)$. These follow from the construction, and for $p>R+1$ also $1\le u\le p-2$. No assertion of disjoint primes in the preceding proof is needed. The logarithmic bound now follows from the small primes, $\log|L_u|=O(R\log R)$ by [the integer height estimate](../theta/extension/uniform/power/README.md), and $\sum_{p\le R+1}\log p=O(R)$.

## 4. Comparing two shifts when the number of exceptional factors grows

Call a surviving row bad if (1) fails for some allowed $S$. Absorb the prime powers belonging to $\mathcal P_u\setminus S$ into $B_u$, writing the resulting integer as $B'_u$. Equations (2) for the derivative and the preceding bound give
$$
 \log B'_u\le O(R\log R)+L e^{-10B}\le 2L e^{-10B}.
$$
If two distinct rows $u,v$ are bad, the nonzero real logarithm $\ell=\log((m-u)/(m-v))$ has $|\ell|\le2R/m$. Write it as the logarithm of $B'_u/B'_v$ plus the signed prime logarithms for the two exceptional sets $\mathcal S$ and the two deleted subsets $S$, with their integral exponents. Drop the base $B'_u/B'_v$ if it equals one and combine repeated primes if desired. Every exponent has absolute value at most $2L/\log2$.

Use the rational case of [Matveev, Corollary 2.3](https://doi.org/10.1070/IM2000v064n06ABEH000314) as in [the previous logarithmic estimate, equation (4)](../zetabridge/logarithms.md). The factor for a rational base of height $H$ (larger of the coprime numerator and denominator) is $64\log H$. The product of the factors for the two sets $\mathcal S$ is at most
$$
 (128 T)^{(8+o(1))T/B}=\exp((8+o(1))B)
$$
because $B^2=T\log T$. The two deleted subsets contribute at most $e^B$. The rational base, if present, has logarithmic height at most $2L e^{-10B}$. Thus
$$
 L-\log(2R)\le -\log|\ell|
 \ll T L e^{-10 B}\exp((9+o(1))B)=o(L),
$$
a contradiction. There is at most one such bad row. This proves (1) with the stated uniformity.

## 5. Many simultaneous twists

In the linear case each $p>X$ in $\mathcal P_u$ occurs for at most one row, and in the quartic case for at most four rows in the same list. Indeed $p\nmid A$ and in the quartic case $p\nmid D$. Distinct $i$ in the range are distinct modulo $p$. Thus (1) with $S$ empty gives at least $(1-o(1))X$ distinct primes in the linear case and at least $(1/4-o(1))X$ in each quartic list.

One may take $Y=\lfloor e^{B/4}\rfloor$ positive integers $D$ for the quartic lists with linearly independent square classes in $\mathbb Q^\times/(\mathbb Q^\times)^2$. Inductively choose a prime $q$ between $e^{B/2}/2$ and $e^{B/2}$ not dividing any previously chosen $D$. Such a prime exists since the earlier integers have at most $O(YT)$ distinct prime factors in total, whereas the prime number theorem gives $\gg e^{B/2}/B$ choices. In particular $q>k$. Among the first $2q$ values $m_0+A j$, $0\le j<2q$, two are divisible by $q$ and at most one of those by $q^2$. Choose $D$ with exact valuation one. It is at most $2qA\le A e^B$ and its class lies outside the span of all earlier ones. This proves the claim.

Consequently the $E_D$ are pairwise nonisomorphic over $\mathbb Q$ since the ratios of their coefficients are not fourth powers. At most one of them is isomorphic to $E_m$ over $\mathbb Q$. From each list one may even take $\lfloor X/(8Y)\rfloor$ primes satisfying (2) and (3) disjointly across all lists, by a greedy choice using the uniform bound on each list. All these conclusions concern a single putative integer zero.

The local fourth powers were imposed by the shape of the shifts. They do not imply global fourth powers or identify the full deformed curves. To exclude a zero by this argument one still needs an incompatibility between the simultaneous vanishing of discrepancies and these local requirements. No such incompatibility is assumed or proved here.

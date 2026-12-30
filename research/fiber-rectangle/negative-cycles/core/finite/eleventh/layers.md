# A power saving for zeros of the original repeated bracket

Original idea by Yuta Shibahara (corcondor). Research developed jointly with AI. Unrefereed.

For $G_m=\operatorname{ad}_{\sigma_3}^{m-1}\sigma_5$ use the integer convention $L_m=L_{G_m}$ of [the reversed recurrence](../eighth/method.md). Put $Z(X)=\#\{1\le m\le X:L_m=0\}$.

**Theorem.** With the exact finite-field certificate in [the companion proof](all11.md),

$$
 \boxed{ Z(X)=O\big(X^{3/4}(\log(2X))^{1/4}\big). }
$$

In particular the set of nonzero indices has natural density one. Any infinite sequence of distinct zero indices would have to satisfy $\nu_{11}(m(m+1))\to\infty$. The theorem leaves open whether even one integer zero exists. No hypothesis on the distribution of good primes is needed.

The mechanism is a second possible step size in each valuation layer. Even where a leading multiplier vanishes, the first discrepancy in an exponential can move from step $11^{s+1}$ to step $2\cdot11^{s+1}$. This also gives a distribution law for $\nu_{11}(L_m)/m$ in Section 5.

## 1. An integral equation for the exponent

Let $D=x\partial_x$ and use

$$
 \begin{aligned}
 W&=x+W^2 W'-2xW(WW')', & B&=(W\partial_x)^3W, \\
 K&=W^3/x^2=\sum_{i\ge1} k_i x^i, &
 \beta&=\sum_{i\ge1}\frac{[x^i]B}{i+1}x^i,\\
 f(m)&=2m^2(m+1), & S_m&=\frac{L_m}{4^{m-1}(m-1)!}.
 \end{aligned}
$$

Here $W,K$ are integral. For $V=WW'$, the identity $B=(W^2V'-V^2/2)'$ makes $\beta$ integral at every odd prime.

Set $z_0=1$, $d z_d=f(m-d)\sum_{i<d} k_{d-i}z_i$ for $d\ge1$, and $z=\sum_{d\ge0}z_dx^d$. The [path identity](../eighth/method.md) gives

$$
 \frac{S_m}{m+1}=[x^m]\beta z,\qquad Dz=f(m-D)(Kz).
 \tag{1}
$$

For clarity the left eigenvector of $P=D+2\partial_x(W^3\partial_xD)$ through degree $m$ has entries $(m+1)z_{m-i}/(i+1)$, $1\le i\le m$. Applying it to $(P-m+1)\cdots(P-1)B$ proves the first equality over the rationals for every $m\ge1$.

Write
$$
 \phi_m(t)=\frac{f(m-t)-f(m)}t
   =-2\big(3m^2+2m-(3m+1)t+t^2\big).
$$

Define $y=z-\phi_m(D)(Kz)$, $G=z/y$, $U=K G=\sum_{i\ge1}U_i(m)x^i$. Since $y(0)=1$ and $Dy=f(m)Kz$, conjugation of $D$ by multiplication by $y$ gives

$$
 \boxed{
 G=1+\phi_m(D+f(m)U)U,\quad U=KG,\quad
 z=G\exp\left(\sum_{i\ge1}\frac{N_i(m)}i x^i\right),\quad N_i=f(m)U_i.
 }
 \tag{2}
$$

In $D+f(m)U$ the second term acts by multiplication. The factor $K$ has zero constant term, so each coefficient of $U$ uses only earlier coefficients. Consequently $G,U$ belong to $\mathbb Z[m][[x]]$. This integrality is essential when $m$ varies.

## 2. Which discrepancy suffices?

Fix an odd prime $p$ and $\nu=\nu_p$. Let $s=\nu(f(m))$. At a fixed residue $m\bmod p$ and fixed finite $s$ define
$$
 \delta_j=U_{jp^{s+1}}(m)-U_{jp^s}(m)\pmod p.
$$
Assume the first nonzero $\delta_j$ occurs at $k\le(p-1)/2$. Put $a=k p^{s+1}$. Write the positive indices in the given layer as unions of progressions
$$
 m=r+a q,\qquad 1\le r<a,\qquad q=b+pT,\qquad 0\le b<p,\quad T\ge0.
 \tag{3}
$$
Use precisely the $r$ in the given residue with $\nu(f(r))=s$. The valuation and $k$ are constant there, since the step is divisible by $p^{s+1}$. The residue $r=0$ is impossible.

**Interpolation lemma.** On each such progression there are series $\sigma(T)$ and $F(T)$ converging on $\mathbb Z_p$, with $\sigma(T)$ always a unit and
$$
 \begin{aligned}
 F(T)&=p^q q!\,\sigma(T)^{-q}\frac{S_m}{m+1}
       &&(T\in\mathbb Z_{\ge0}),\\
 \nu([T^j]F)&\ge j/2-1 &&(j\ge0).
 \end{aligned}
 \tag{4}
$$
In particular, with $\nu(0)=+\infty$,
$$
 \nu(L_m)=\nu((m-1)!)+\nu(m+1)-q-\nu(q!)+\nu(F(T)).
 \tag{5}
$$

### Proof

For series in $T$ over $\mathbb Q_p$ use $v_*(A)=\inf_j(\nu([T^j]A)-j/2)$. The series of finite lower bound, together with zero, form a complete normed ring with $v_*(AB)\ge v_*(A)+v_*(B)$. This follows from coefficientwise completeness with the uniform weighted bound and the Cauchy product. Such series converge throughout $\mathbb Z_p$.

Put $m_0=r+ab$. Then $v_*(m-m_0)=s+3/2$. By integrality in (2),
$$
 v_*(N_i(m))\ge s,\qquad v_*(N_i(m)-N_i(m_0))\ge s+3/2.
$$

Use the integral Artin–Hasse series
$$
 A(x)=\exp\left(\sum_{l\ge0}x^{p^l}/p^l\right)
     =\prod_{p\nmid n,\ n\ge1}(1-x^n)^{-\mu(n)/n}.
$$
Here $\mu$ is the Möbius function. The equality follows by taking logarithms and summing $\mu(n)$ over divisors prime to $p$. Binomial coefficients with exponent in $\mathbb Z_p$ are integral by continuity from nonnegative integers. Define
$$
 C(x)=\prod_{1\le i<a} A(x^i)^{(N_i(m_0)-N_{i/p}(m_0))/i}
$$
with $N_{i/p}=0$ if $p\nmid i$. Each exponent is integral. This is immediate for $\nu(i)\le s$. For $\nu(i)=s+1$ it follows from $\delta_j=0$ at $i=j p^{s+1}<a$. Higher valuations do not occur.

Put $h_d=[x^d]D\log C$. Telescoping over $i=d/p^l<a$ yields $h_d=N_d(m_0)$ for $d<a$ and $h_a=N_{a/p}(m_0)$. All $h_d$ are divisible by $p^s$. Therefore
$$
 \sigma(T)=\frac{N_a(m)-h_a}{k p^s}
$$
has unit constant term by $\delta_k\ne0$, and its nonconstant part has $v_*\ge3/2$. Both $\sigma$ and its geometric-series inverse have $v_*=0$.

Separate the single term of degree $a$ in the logarithm by writing
$$
 \beta z=\exp(\sigma x^a/p)\,R(x,T),\qquad
 R=\beta G C\exp\left(\sum_{d\ne a,\ d\ge1}e_d x^d\right),
 \quad e_d=\frac{N_d(m)-h_d}{d}.
$$

For $d<a$, $v_*(e_d)\ge1/2$. For $d>a$, $v_*(e_d)\ge s-\nu(d)$. Let $c=1/(p-1)$, so $\nu(l!)\le c l$. Each term $e_d^l/l!$ for $d<a$ has nonnegative weighted valuation. For $d>a$ use
$$
 \frac{a}{d}(\nu(d)-s+c)\le
 \theta:=\max\left\{c,\ \frac{k(1+c)}{k+1},\ \frac{k(2+c)}p\right\}<1 .
$$
The cases are $\nu(d)\le s$, $\nu(d)=s+1$ with $d\ge(k+1)p^{s+1}$, and $\nu(d)=s+t$ with $t\ge2$. In the last case $(t+c)/p^{t-1}$ decreases with $t$. The strict bound uses $k\le(p-1)/2$. Multiplying the exponential factors gives
$$
 v_*([x^j]R)\ge-\theta j/a.
$$
All coefficients of $\beta G C$ have nonnegative weighted valuation.

Now define
$$
 F(T)=\sum_{l\ge0}p^l q_{\underline l}\,\sigma(T)^{-l}[x^{r+al}]R,
 \qquad q_{\underline l}=q(q-1)\cdots(q-l+1).
$$
The empty product is one. Since $q=b+pT$, every falling factorial has $v_*\ge0$. The terms have lower bounds $(1-\theta)l-\theta r/a$, tending to infinity and all greater than $-1$. This proves convergence and the coefficient estimate. At integer $T\ge0$ the sum stops at $l=q$. Extracting degree $m$ from $\exp(\sigma x^a/p)R$ proves (4), hence (5).

## 3. A complete check at the prime 11

For $s=0$, computing (2) through degree 22 over $\mathbb F_{11}$ gives

| $m\bmod11$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $\delta_1$ | 5 | 2 | 8 | 3 | 9 | 0 | 5 | 1 | 3 |
| $\delta_2$ | 6 | 8 | 9 | 5 | 9 | 6 | 0 | 4 | 8 |

For $s>0$, $m\equiv t\in\{0,-1\}$ and (2) reduces to $U=K+K\phi_t(D)U$. To compare with the forward series $H$ in [the companion proof](all11.md), expand $[x^d]U$ in compositions of $d$. Each part $i$ contributes $k_i$, and each proper partial sum $u$ contributes $\phi_t(u)$. When $p\mid d$, reversal replaces the latter by $\phi_t(-u)$, equal to $-2u(u+1)$ for $t=0$ and $-2(u-1)^2$ for $t=-1$. Thus $[x^d]U=[x^d]H$ modulo $p$ at all the required indices.

The two all-depth checks give $k=1$ or $2$ in every layer. More explicitly, $k=2$ exactly in the following cases, and $k=1$ elsewhere.

* $s=0$ and $m\equiv6\pmod{11}$.
* $\nu_{11}(m)=h\ge1$ and $s=2h\equiv0\pmod{10}$.
* $\nu_{11}(m+1)=h\ge1$ and $s=h\equiv16\pmod{20}$.

The second discrepancy at $s=0$ and the structural certificate together cover all positive integers. The step $a$ is always prime to 5.

## 4. Counting possible integer zeros

For any $A(T)$ satisfying the bound of (4), division by $T-u$ at a root $u\in\mathbb Z_p$ increases the weighted lower bound by $1/2$. Indeed the coefficient at $T^i$ of the quotient is $\sum_{j>i} [T^j]A\,u^{j-i-1}$. After removing $M$ distinct roots and evaluating at any $T_*$ with $F(T_*)\ne0$ we get
$$
 M\le 2(1+\nu(F(T_*))).
 \tag{6}
$$

Such a point exists uniformly. At $p'=5$ the earlier [unit test](../eighth/lift.md) applies with $s'=0,r'=1$ because $c_5(1)=4\bmod5$, $f(1)=4$ and $S_1/2=1/2$ is a unit. Hence every $m\equiv1\bmod5$ has $L_m\ne0$. Since $5\nmid 11a$, choose $0\le T_*\le4$ making $m_*=r+a(b+11T_*)\equiv1\bmod5$. We have $m_*<55a$.

For nonzero $L_m$ one has $\log |L_m|=O(m\log(2m))$. For example the [coefficient growth bound](../ninth/borel.md) gives $|k_i|,|[x^i]B|\le (C_0m)^{C_0 i}$ for $1\le i\le m$ by fixed products and derivatives. In (1) each path has total degree $m$ including the seed, at most $m$ factors $f(m-d)/d$ of magnitude $O(m^3)$, and there are at most $2^m$ paths. The remaining factors $(m+1)4^{m-1}(m-1)!$ obey the same logarithmic estimate. Since $L_{m_*}$ is a nonzero integer, (5) gives
$$
 \nu_{11}(F(T_*))\le\nu_{11}(L_{m_*})+q_*+\nu_{11}(q_*!)
      =O(a\log(2a)).
$$
Thus each progression (3) has $O(a\log(2a))$ possible integer zeros. In particular any fixed bound on $\nu_{11}(m(m+1))$ allows only finitely many.

For $p=11$ and $h\ge1$ count the progressions in (3).

* If $\nu_p(m)=h$, then $a\le 2p^{2h+1}$ and $p^h\mid r$. There are $O(p^h)$ progressions including the choices of $b$.
* If $\nu_p(m+1)=h$, then $a\le 2p^{h+1}$ and $p^h\mid r+1$. There are $O(1)$ progressions.

The $s=0$ classes contribute $O(1)$ zeros. Summing (6) through $h\le H$ and counting the two residual classes $0,-1\bmod p^{H+1}$ trivially yields
$$
 Z(X)=O\left((H+1)p^{3H}+X/p^H+1\right).
$$
Choose $p^H$ within a factor $p$ of $(X/\log(2X))^{1/4}$ to obtain the theorem.

## 5. Distribution of the valuation

As $m$ ranges uniformly through the nonzero indices up to $X$, $\nu_{11}(L_m)/m$ converges in distribution to a discrete law. Give $s=0,k=1$ mass $8/11$ and $s=0,k=2$ mass $1/11$. For each $h\ge1$ give each of the two layers in Section 4 mass $10/11^{h+1}$ with $s,k$ as in Section 3. Place each mass at
$$
 \boxed{\frac{1-1/(k\,11^s)}{10}.}
$$

Indeed on any fixed progression the factorials in (5) give this slope since $\nu_{11}(n!)=n/10+O(\log(2n))$ by counting multiples. To remove the remaining term, (6) gives only finitely many roots of $F$ in $\mathbb Z_{11}$. Outside their disks of radius $11^{-j}$ the valuation of $F$ is bounded above by compactness and bounded below by (4). Each disk has relative density $11^{-j}$ in the parameter $T$. Letting $j$ increase gives convergence to the slope in relative density. Finally truncate the valuation layers and use the vanishing density of the two tails as the truncation increases. This proves the distribution statement, with no pointwise bound asserted near a root.

## Reproduction

Run `python3 -B layers.py` and `python3 -B all11.py` from this directory. [Local checks](layers.py) and [output](layers.txt) cover the finite table, the prime 5 and an exact comparison of (2) with the paths and matrix calculation through degree 55. The [companion certificate](all11.md) verifies the infinitely many structural layers by a finite cycle of algebraic series.

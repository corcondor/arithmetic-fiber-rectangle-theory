# The 11-adic and 41-adic roots as the ODE parameter moves

Original idea by Yuta Shibahara (corcondor). Research developed jointly with AI. 31 December 2026. Unrefereed.

Use the [same deformation](../fifteenth/pencils.md)

$$
W_t=x+t\{W_t^2W_t'-2xW_t(W_tW_t')'\}=W(tx)/t.
$$

Here $L_m(t)$ is the depth-$m$ polynomial obtained by using $W_t$ in the original triangular construction. Thus $L_m(1)=L_{G_m}$ for the original iterated bracket. We study all positive indices $m$ **outside the two classes $0,-1\bmod p$**.

**Theorem.** For every fixed unit $t\in\mathbb Z_p^\times$ the number of positive integer indices in this domain with $L_m(t)=0$ is at most **5 at 11** and **6 at 41**. The bound is zero on the entire discs $t\equiv2\bmod11$ and $t\equiv5,9,33,38,40\bmod41$, respectively. For $t\equiv1\bmod p$ the bounds are 1 at 11 and 2 at 41.

The last three possible zeros have an additional property. Write $t=1+pZ$. Each lies on one of the following progressions, where the interpolated root $T=\alpha_r(Z)$ is an analytic bijective isometry of $\mathbb Z_p$. The table gives the affine equations determining its first digit.

| $p$ | $m$ | Equation modulo $p$ |
|---:|---:|---:|
|11|$17+22T$|$7+5T+3Z=0$|
|41|$63+82T$|$7+19T+25Z=0$|
|41|$79+82T$|$26+10T+11Z=0$|

For example $\alpha_6(Z)\equiv3+6Z\bmod11$. In particular every $T\ge0$ occurs on this branch at a unique $Z\in\mathbb Z_{11}$. These deformation parameters form a countable dense subset. The [original 11-adic root](../eleventh/exception.md) is $\alpha_6(0)$. Density gives no answer to whether $\alpha_6(0)$ is a nonnegative integer.

## 1. Common coordinates

Set $D=x\partial_x$, $f(m)=2m^2(m+1)$,

$$
K_t=W_t^3/x^2,\quad V_t=W_tW_t',\quad
\beta_t=(W_t^2V_t'-V_t^2/2)/x,\quad
S_m(t)=L_m(t)/(4^{m-1}(m-1)!).
$$

Both $[x^i]K_t$ and $[x^i]\beta_t$ scale from $t=1$ by $t^{i-1}$, with coefficients integral at odd primes. The [reversed recursion](../eighth/method.md) and its [exponential factorization](../eleventh/layers.md) are algebraic in these inputs. They give

$$
z_0=1,\qquad jz_j=f(m-j)[x^j](K_t z),\qquad
\frac{S_m(t)}{m+1}=[x^m]\beta_t z,\qquad
z=G\exp\Big(\sum_{i\ge1}N_i(m,t)x^i/i\Big).
$$

Here $\phi_m(u)=(f(m-u)-f(m))/u$,

$$
G=1+\phi_m(D+f(m)U)U,\qquad U=K_tG,\qquad N_i(m,t)=f(m)[x^i]U.
$$

The series $U,G$ have coefficients in $\mathbb Z[m,t]$ by triangularity.

Take $1\le r\le p-2$, $1\le t_0\le p-1$ and $t=t_0+pZ$. Define

$$
C_r(t)=\frac{S_r(t)}{r+1},\quad C_0=C_r(t_0)\bmod p,\quad
\delta_j=([x^{jp}]U-[x^j]U)_{m=r,\,t=t_0}\bmod p .
$$

Write $k$ for the first $j$ with $\delta_j\ne0$. At 11 and 41 every pair here has $k\le3$. For $k>1$ every seed $C_0$ is nonzero. These two statements follow from the finite calculation in Section 5.

All reductions of analytic functions below are coefficientwise. A restricted integral series has integral coefficients tending to zero as their total degree tends to infinity. A nonzero reduction of degree $d$ in one variable bounds the number of distinct integral roots by $d$. Indeed at a root $u$ the quotient by $T-u$ has coefficients $b_i=\sum_{j>i}a_j u^{j-i-1}$, still integral and restricted. Reducing the product lowers the degree of the quotient by one.

## 2. Joint interpolation in index and parameter

### A unit first discrepancy

If $k=1$, write $m=r+pT$. The [path interpolation](../eighth/lift.md), with the [full tail convention](../twelfth/minus.md), gives an integral restricted series $F(T,Z)$ satisfying

$$
F(T,Z)=\frac{S_m(t)}{(m+1)z_{pT}},\quad
\nu_p L_m(t)=\nu_p F(T,Z)\quad(T\in\mathbb Z_{\ge0}),\qquad F(0,Z)=C_r(t).
$$

To see the extra variable is legitimate, use the ring of series in the path variable $J,T,Z$ whose coefficient of total degree $d$ is in $p^d\mathbb Z_p$. Every jump and terminal weight belongs to this ring by $t=t_0+pZ$. At an intermediate vertex the denominator has unit constant and linear coefficient divisible by $p$. Split paths at visited multiples of $p$. The final tail after the last visited multiple $(T-l)p$ may have any length $0\le b< r+lp$ provided no positive partial distance is divisible by $p$. Jumps can cross unvisited multiples. The leading block is a unit modulo $p$ since its residue is $f(r)\delta_1$ by the [composition identity](../fifteenth/pencils.md). In the interpolated ratio equation, substitution of integral affine shifts and inversion of units preserve this ring and are nonexpanding for the uniform coefficient metric. All terms involving an unknown ratio carry $p^{l-1}$ for $l\ge2$, so the contraction still applies. The terminal sum carries $p^l$, and the output retains the degree bound. Thus $F\equiv C_0$ and, if $C_0=0$, $F/p$ reduces to an affine polynomial in $T,Z$.

### Later first discrepancies

For $k=2,3$ put $a=kp$, $m_0=r+ep$, $m=m_0+aT$ with $0\le e< k$. We extend the [one-variable slope proof](../thirteenth/slopes.md). The product

$$
H=\prod_{1\le i<a}\mathcal A(x^i)^{(N_i(m_0,t_0)-N_{i/p}(m_0,t_0))/i},
\qquad
\mathcal A(x)=\exp\Big(\sum_{l\ge0}x^{p^l}/p^l\Big)
$$

uses $N_{i/p}=0$ for nonintegral subscripts. The exponents are integral by the vanishing discrepancies below $k$ and $a< p^2$. Artin–Hasse integrality gives integral coefficients of $H$. Set

$$
h_i=[x^i]D\log H,\qquad E_i=(N_i(m,t)-h_i)/i,\qquad
\sigma=p E_a,\qquad R=\beta_t G H\exp\Big(\sum_{i\ne a,\,i\ge1} E_i x^i\Big).
$$

Telescoping gives $h_i=N_i(m_0,t_0)$ for $i< a$ and $h_{jp}=N_j(m_0,t_0)$ for $k\le j< p$. Thus $\sigma$ has constant reduction $\sigma_0=f(r)\delta_k/k\ne0$ and restricted integral inverse. Define

$$
F_e(T,Z)=\sum_{\ell\ge0}
p^\ell T_{\underline\ell}\sigma^{-\ell}[x^{m_0+a\ell}]R ,
\quad T_{\underline\ell}=T(T-1)\cdots(T-\ell+1).
$$

For nonnegative integer $T$ this terminates. Restoring the missing exponential gives

$$
F_e=p^T T!\sigma^{-T}\frac{S_m(t)}{m+1},\quad
\nu_p L_m(t)=\nu_p((m-1)!)-T-\nu_p(T!)+\nu_p F_e .
\tag{1}
$$

For $i< a$ prime to $p$ the entire coefficient $E_i$ is divisible by $p$. For $i=jp< a$ its reduction is

$$
E_{jp}\equiv\big(kT\partial_m N_{jp}+Z\partial_t N_{jp}\big)(r,t_0)/j .
$$

For $i>a$ each coefficient has valuation at least $-\nu_p(i)$. Put $c=1/(p-1)$ and $\theta=k(1+c)/(k+1)$. The factorial loss per factor of an exponential is at most $c$. Below $a$ the worst cost per unit of $x$-degree, multiplied by $a$, is at most $ck\le\theta$. Above $a$ it is at most $(\nu_p(i)+c)a/i\le\theta$ by considering $\nu_p(i)=0,1,\ge2$. Hence the $\ell$th summand has valuation at least $(1-\theta)\ell-\theta m_0/a>-1$. This proves restricted integrality, and the bound is positive from $\ell=k+1$ since $p>(k+1)^2$ in all cases here.

In the remaining terms the required degree is below $k(k+1)p< p^2$. Only factors at $jp$ with $j\ge k+1$ can lose a digit, and no such multiplicity reaches $p$. Exactly $\ell$ such losses are needed modulo $p$, since an additional factor would exceed the available degree. The remaining degree is at most $r+(e-\ell)p$, allowing at most $e-\ell$ linear terms at smaller multiples of $p$. This proves $\deg\overline F_e\le e$ in both variables together. For equality all costly factors must be at $(k+1)p$ and all smaller linear ones at $p$, leaving the degree-$r$ coefficient $C_0$. The binomial sum over $\ell$ yields the homogeneous part

$$
[\overline F_e]_{\deg e}
=\frac{C_0}{e!}(\Lambda T+\Xi Z)^e,\quad
\Lambda=k\partial_m N_p(r,t_0)+\frac{k\delta_{k+1}}{(k+1)\delta_k},\qquad
\Xi=\partial_t N_p(r,t_0)=f(r)\partial_t\delta_1(t_0).
\tag{2}
$$

The derivative is taken on the polynomial before evaluation. In particular $\overline F_0=C_0$.

## 3. Simple branches and polynomial norms

Use $A+BT+CZ$ for the reduction of $F/p$ at a $k=1$ seed zero, and of $F_1$ at $k>1$. If $B$ is a unit, the root in $T$ is a restricted analytic function $\alpha_r(Z)$ and the valuation of the corresponding series is exactly $\nu_p(T-\alpha_r(Z))$. Indeed solving for $T$ leaves an affine term and $p$ times a restricted integral series. Iteration is a strict contraction in the restricted series ring in $Z$. The divided difference in $T$ is a unit. If $C$ is a unit too, interchanging variables gives an analytic inverse, and both functions are 1-Lipschitz. This proves the isometry assertion. The first table comes from the three rows $t_0=1$ in the [certificate](eleven16.txt).

For $p=41$ the following eight rows have $k=2$ and both slopes nonzero. The entries give the first digit of a simple root in the parameter for **every** $m=r+41(1+2T)$, $T\ge0$.

| $r$ | $t_0$ | $C_0$ | $\delta_2$ | $A$ | $B$ | $C$ |
|---:|---:|---:|---:|---:|---:|---:|
|1|3|21|6|14|9|38|
|1|24|21|22|34|13|28|
|3|6|15|2|7|14|27|
|3|32|14|17|5|40|30|
|9|28|4|39|5|37|3|
|27|14|12|38|8|6|19|
|27|37|33|15|39|16|26|
|39|30|8|9|0|10|13|

Explicitly, $t_*=t_0+41Z_*$ with $Z_*\equiv-(A+BT)/C\bmod41$. Formula (1) preserves the order of vanishing in $Z$ because its prefactor has no zero. The root $t_*$ of $L_m(t)$ in $\mathbb Q_{41}$ is therefore simple. For $E=\mathbb Q(\sqrt{481})$, 41 is [inert](../fifteenth/norm41.md), so a norm of a polynomial over $E$, even times a nonzero rational scalar, has even order at every $\mathbb Q_{41}$-rational root. This rules out such a norm on these progressions. The displayed offsets are the odd block counts $1+2T$ only. For $m=r+82T$ these same discs instead give $\overline F_0=C_0\ne0$.

## 4. Singular reductions and completion of the square

There are only two rows with $B=0$. For $(p,t_0,r)=(41,10,33)$ the affine reduction is 21, giving no zero. For $(11,5,8)$ we have $k=2$, $\delta_2=9$, $\overline F_1=10Z$. A root requires $Z=11Y$. In fact

$$
\boxed{F_1(T,11Y)/11\equiv 9+9T^2-Y\pmod{11}.} \tag{3}
$$

To certify the degree needed for (3), give series in $T,Z$ the weighted valuation $\inf(\nu_{11}(\text{coefficient})-d/4)$ over total degrees $d$. Here $a=22$, $m_0=19$, $\theta=11/15$. The coefficients of $\beta_t,G,\sigma,\sigma^{-1}$ have nonnegative weighted valuation. For $i< a$ prime to 11, $E_i$ has weighted valuation at least $3/4$, and $E_{11}$ at least $-1/4$. Thus $2(c+1/4)=7/10< \theta$ still suffices below $a$, while the bound above $a$ is unchanged. Counting also the weight of the falling factorial, the $\ell$th summand has weighted valuation at least

$$
(1-\theta-1/4)\ell-\theta\,19/22=\ell/60-19/30 .
$$

For $d\ge7$, $d/4-19/30>1$, so these coefficients vanish modulo $121$. After $Z=11Y$ and division by 11, the only $Y$-term modulo 11 comes from $10Z$. For $Y=0$, the seven values at $T=0,\ldots,6$ are $9,7,1,2,10,3,3$. They determine the polynomial of degree at most six and prove (3).

At 41 there are four rows with $k=3$. All have $B\ne0$. The reductions for $e=2$ have the following coefficients and discriminant in $T$.

| $(t_0,r)$ | coefficients of $1,T,Z,T^2,TZ,Z^2$ | discriminant |
|---|---|---|
|$(10,24)$|$23,29,37,1,24,21$|$11+14Z$|
|$(14,24)$|$19,7,18,10,9,1$|$27+21Z$|
|$(22,29)$|$33,26,39,26,29,14$|$32+35Z$|
|$(36,2)$|$14,36,20,17,28,26$|$16$|

There is also an exact local description for all these quadratics. Write $P(T,Z)$ for the restricted series in question, using $Y$ instead of $Z$ in (3), and $u$ for the displayed unit coefficient of $T^2$. Its derivative in $T$ reduces to an affine function of slope $2u$. The simple-branch argument gives its unique analytic critical point $b(Z)$. Expanding around $b$ gives

$$
P(b+V,Z)=P(b,Z)+u V^2(1+pR(V,Z))
$$

with $R$ restricted integral. The square root of $1+pR$ is a restricted series congruent to 1, by contraction or binomial expansion. Therefore $S=V\sqrt{1+pR}$ is a bijective analytic isometry in $V$ at fixed $Z$. The exact root test becomes

$$
S^2=-P(b(Z),Z)/u .
$$

The right side reduces to the discriminant divided by $4u^2$. Whenever this is affine with unit slope, it is itself a bijective analytic isometry of the parameter. This includes (3), where the reduction is $(Y-9)/9$. In the final 41-adic row the reduction is always a nonzero square, giving exactly two distinct 41-adic roots for every parameter on that disc. These counts concern the interpolated variable, with no inference that either root is a nonnegative integer.

## 5. Exact certificate and count

Run from this directory with Python 3.10 or later.

~~~sh
python3 -B eleven16.py | diff -u eleven16.txt -
~~~

[The program](eleven16.py) uses the original [series generator](../thirteenth/reductions.py). For each $(t_0,r)$ it computes the seed and path coefficient $c_p=[x^p]K_t z$ at $m=r$ modulo $p^2$. The latter reduces to $\delta_1$ by the polynomial composition formula. Every pair with a vanishing seed or first discrepancy is checked independently through $\delta_3$ using the triangular recursion for $U$. The finite counts are

| $p$ | both units | $k=1,\ C_0=0$ | $k=2$ | $k=3$ | total pairs |
|---:|---:|---:|---:|---:|---:|
|11|77|6|7|0|90|
|41|1470|37|49|4|1560|

To evaluate the affine and quadratic reductions, store $p^{\nu_p(j!)}z_j$ as in the [scaled triangular computation](../fifteenth/pullback.md). For (1) carry $\nu_p((m-1)!)-T-\nu_p(T!)$ extra digits before the exact division. Replacing $\sigma$ by its unit residue is valid modulo $p$ and, at a zero modulo $p$, through modulus $p^2$. When $k=1$ use the ratio defining $F$, whose scaled denominator is a unit. Three sample points determine each affine reduction and six determine each quadratic since the degree bound has already been proved. The code checks the parameter slope by differencing $c_p$ or the seed at $t_0,t_0+p$, and checks the quadratic part against (2).

For each fixed $t_0$, sum one per nonconstant affine reduction with $B\ne0$, zero for the constant 21, two for (3), and two additional roots per $k=3$ row. All other progressions have unit reduction. The [output](eleven16.txt) records the sum for every $t_0$ and gives the maxima in the theorem. These bounds apply with no cutoff on $m$. They do not address the two excluded classes or settle the global nonvanishing of $L_m(1)$.

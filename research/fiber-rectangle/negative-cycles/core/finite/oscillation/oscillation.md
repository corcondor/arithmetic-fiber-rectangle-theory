# Sharp order of sign changes on simultaneous arithmetic progressions

Research question and direction by Yuta Shibahara (corcondor). This argument was developed with ChatGPT. Unrefereed. The proof uses a fixed computer-assisted continuation. It uses no scan over the order of the bracket.

## 1. Statements

Let $a_m=w_{\rm seq}(m)R_m$, where $w_{\rm seq}(s)=\sqrt\pi(s+1)\Gamma(s)/(4\Gamma(s+1/2))$ and $R_m=L_m/L_m(0)$ as in the [sign-interval note](Bracket_sign_intervals.pdf). Thus $a_m$ has the sign of $L_m$. Count sign changes after deleting zero entries.

**Theorem.** There are constants $c,\gamma>0$ and infinitely many integers $N$ such that **simultaneously for every** $1\le d\le\gamma N^{2/3}$ and every $b\bmod d$, the list

$$
(L_m:N\le m\le 2N,\quad m\equiv b\bmod d)
$$

in increasing order has at least $cN^{1/3}$ changes of sign. In each such $[N,2N]$, there are at least $c' N^{1/3}$ maximal runs of consecutive strictly positive terms of length at least $c'N^{2/3}$, and as many strictly negative runs. Maximality is relative to the interval. In particular

$$
0<\limsup_{N\to\infty}N^{-1/3}
\#\{\text{sign changes on }[N,2N]\}<\infty.
$$

The upper bound holds at every large scale by the sign-interval note. The lower bound is on a subsequence. The proof does not determine a spacing constant.

**Consequence for the actual determinant.** There are $\gg N^{1/3}$ distinct real zeros of $\mathcal D(s,1)$ in each of these intervals. Using the [arithmetic interval theorem](../cusp/README.md), all but $O((\log N)^9\log\log(3N))$ of these distinct zeros are nonintegral. Indeed $d(s)=w_{\rm seq}(s)\mathcal D(s,1)/T(s)$ is real analytic with $d(m)=a_m$ for large integers and the prefactor is nonvanishing there. Each sign change brackets a different real zero. We count positions without assuming simplicity. The analytic function $d(s)$ is distinguished by its argument from an integer modulus $d$.


## 2. A real segment reaching past the complex obstruction

Use $q=Q(u)$, $w=(4\rho)^{1/3}$ and the functions $g_m$ of [the branch argument](branch.md). Write $\lambda=m^{1/3}$ and set

$$
\sigma=\limsup_{m\to\infty}\frac{\log|a_m|}{m^{1/3}},\qquad \log 0=-\infty.
$$

It is finite by the forward estimate and satisfies $\sigma\ge\Re q_*>-1.61$ by Theorem A of that argument. Only the exponential lower bound there is needed. The [real continuation](real_axis.py) uses 280 steps of $-1/256$ from zero and the certified real normalization of $Q(0)$. Every step has positive $\rho$ by the endpoint bounds and the disk test of [the action certificate](Certificate.md). At $u=-35/32$, $q<-1.70$ (see [transcript](real_axis.txt)). Hence the coefficients of $P$ in $q$ and $B$ are analytic on a neighborhood of every compact real segment in $(-1.70,\infty)$.

The real-ray comparison and compact transport in the branch argument give, uniformly on each such compact segment,

$$
g_m(q)=w(q)^{-2}K_m e^{-q\lambda}(1+O(\lambda^{-1})),\qquad
K_m\asymp m^{-1/6},\quad K_m>0.
$$

In particular $g_m$ is positive there for large $m$. Starting at a larger fixed positive $q_0$ and moving left, the constant part of the scaled first-order system in $(w^2g_m,\partial_q(w^2g_m)/\lambda,\partial_q^2(w^2g_m)/\lambda^2)$ has eigenvalues $\lambda$ times the three cube roots of $-1$. After factoring out $e^{-\lambda q}$ its propagator is bounded along this direction. The perturbation is $O(1/\lambda)$, giving the assertion including the corresponding first two scaled derivatives by variation of constants. On disks of radius $r$ about a real point we need only an upper bound with the extra factor $C e^{C\lambda r}$, immediate from the system. Thus

$$
B(q)=\sum_{m\ge1}a_m g_m(q),\qquad q>\sigma
$$

by normal convergence in small neighborhoods and continuation from the Laplace base of the sign-interval note. Every fixed power of $P$ may be applied termwise.


## 3. Subtracting the average over residue classes

We need the eigenfunction at complex spectral parameter $z$. In the inverse integral equation on page 4 of the note use a positive integration ray and replace $m$ by $z$, defining powers by the real logarithm. With $Z(s)=s^2/(1+s^2)$, $A(s)=\sqrt{1+s^2}$, $X(s)=s(1+s^2)/2$ this gives

$$
b_z(0)=1,\qquad b_z'(s)=-\frac{A(s)}{X(s)}
\int_0^s\frac{K(s,v)b_z(v)}{A(v)}
\exp\left(z\log\frac{Z(v)}{Z(s)}\right)dv .
$$

The exponential has modulus at most one for $\Re z>0$. The ordered integrals give holomorphy in $z$ and $|b_z(s)|\le C e^{Cs}$ uniformly. Define

$$
g_z=p\int_0^\infty e^{-ps} Z(s)^z b_z(s)\,\frac{ds}{A(s)}
$$

at the original Laplace base ($x=2/p^2$). This solves $Pg_z=zg_z$ for $\Re z>5$. Indeed the transformed equation follows by differentiation, and the integrations by parts of Part XII have zero lower boundary terms since the integrand before the Laplace weight vanishes as $O_z(s^{2\Re z})$ with its first two derivatives losing at most the corresponding powers. These derivative bounds follow from the integral equation by $v=ts$ at zero. On the rest of the ray the derivatives grow at most exponentially by the kernel bounds. This also proves agreement with $g_m$ at integer points.

On a disk about a large enough base $p$, $|g_z|\le C_D e^{-D(\Re z)^{1/3}}$ with $D$ arbitrarily prescribed, by page 4. Continue the system to a fixed compact real segment as in Section 2. Scaling the two derivatives by $|z|^{-1/3},|z|^{-2/3}$ and using Cauchy's estimate for the initial data gives $|g_z|\le C e^{C |z|^{1/3}}$ on a fixed neighborhood. Dependence on $z$ is holomorphic there.

For integers $d\ge1$ and $b$, put

$$
F_{d,b}(q)=d\sum_{m\equiv b\bmod d,\ m\ge1} a_m g_m(q),\qquad q>\sigma.
$$

**Uniform continuation lemma.** All these functions continue to one disk about $\sigma$ on which $|F_{d,b}|\le C e^{C\sqrt d}$, with absolute constants.

Indeed, the meromorphic kernel

$$
J_{d,b}(z)=\pi\cot(\pi(z-b)/d)-\pi\cot(\pi z)
$$

has residues $d\,{\bf 1}_{m\equiv b}-1$ at integers $m$. Fix a large half-integer $h$ and an angle $0< \theta< \pi/6$. On the two rays $z=h+t e^{\pm i\theta}$, $t\ge0$, we have

$$
|J_{d,b}(z)|\le C d e^{-ct/d}.
$$

For $|\Im z|\ge d$ the limiting constants of the cotangents cancel. Otherwise use the distance from the poles, bounded below in the $z$ variable since the rays issue from a half-integer at a fixed positive angle.

At the Laplace base, $F_{d,b}-B$ is the finite sum of the indicated residue terms below $h$ plus the integral of $d(z)g_z J_{d,b}(z)/(2\pi i)$ on the boundary rays of this sector (lower ray outward). Close by vertical segments with large half-integral real part and use the estimate $|d(z)|\le C e^{C |z|^{1/3}}$ of page 8, taking $D$ large enough to dominate it. On the closing segments the kernel is $O(d)$ for fixed $d$. The two infinite rays give normal convergence throughout the compact continuation since

$$
Cd\int_0^\infty e^{C t^{1/3}-ct/d}\,dt\le C' e^{C'\sqrt d}
$$

by maximizing the exponent with half its negative term reserved for integration. The finite terms cost $O(d)$ and $B$ itself is regular. This proves the lemma by analytic continuation.

As $P$ is of order three with bounded analytic coefficients on a smaller disk, $j$ Cauchy estimates on disks of equally decreasing radii give for $q$ in a still smaller disk about $\sigma$ and all $j\ge1$,

$$
|P^j F_{d,b}(q)|\le C e^{C\sqrt d}(Cj)^{3j}.
\tag{1}
$$


## 4. Preserving a large sample on a grid

Select an unbounded sequence $n$ along which $\log|a_n|=\sigma L+o(L)$, $L=n^{1/3}$. Use the following fact. For every $\epsilon>0$ and every prescribed upper bound on the small number $\delta>0$, we can choose $\delta$ below that bound, and then $c_1,\gamma_1>0$, so that for all large selected $n$, for every $d\le\gamma_1 L^2$, every $b$ and every real monic polynomial $W$ of degree $l\le c_1 L$ with roots in $[1/2,2]$, there is a grid point $x=m/n$, $m\equiv b\bmod d$ with

$$
|x-1|\le\delta,\qquad
\log|a_m W(x)|\ge(\sigma-\epsilon)L .
\tag{2}
$$

To prove this, let $f(x)=d(nx)$ using the analytic interpolation, with $\log |f|\le C L$ on a fixed disk about 1. Its center value has logarithm $\sigma L+o(L)$. The number $J$ of zeros in $|x-1|\le r=\sqrt\delta$ is at most $C' L/|\log\delta|$ by Jensen in the fixed disk. Remove their Blaschke factors for the disk of radius $2r$ centered at one. The remaining factor has the same upper bound and is zero-free on the open disk of radius $r$. By Harnack applied to $CL$ minus its log modulus, moving from 1 to $|x-1|\le\delta$ loses at most $C''\sqrt\delta L$ in its log modulus.

For each removed zero $\alpha$ divide the modulus of its Blaschke factor by its modulus at 1. On this interval the ratio is at least $\tfrac12|x-\alpha|/|1-\alpha|$. For $|1-\alpha|\ge2\delta$ the cost is therefore at most $\log 4$. For nearer zeros the ratio is at least $|x-\alpha|/(4\delta)$.

Write $Q$ for the number of grid points in the interval. For large $n$, $Q\ge\delta n/d\ge\delta L/\gamma_1$. Delete one nearest point for each nearer zero and each root of $W$, choosing $\gamma_1$ small enough to keep $Q'\ge Q/2$ points. For each such zero or root, the $j$th smallest distance among the survivors is at least $jd/(2n)$ since a deleted nearest point is also in the closed disk of that distance. The geometric mean of the distances is at least $Q'd/(2en)\ge\delta/(4e)$. Thus the average logarithmic loss relative to the anchor, including the polynomial, is at most

$$
C''\sqrt\delta L+C'''J+l\log(4e/\delta).
$$

Choose $\delta$ sufficiently small, then $c_1$ sufficiently small, and finally $\gamma_1$ as above. At least one point satisfies (2). No lower bound for a prescribed individual grid point has been used.


## 5. The moment argument

Take $N=\lfloor2n/3\rfloor$ for the selected sequence. Fix a small constant $\tau>0$, $q=\sigma+3\tau$, $k=\lfloor\tau L\rfloor$. Choose $\tau$ so that $q$ lies inside the disk for (1) and $(2C\tau)^{3j}\le e^{-12j}$ for $C$ there. For any polynomial $W$ from Section 4 with $l\le\tau L/2$, its coefficient norm is at most $3^l$. Applying (1) for $k\le j\le k+l$ gives, for sufficiently small $\gamma>0$ and $d\le\gamma L^2$,

$$
\left|d\sum_{m\equiv b\bmod d} a_m g_m(q)(m/n)^k W(m/n)\right|
=\left|(P/n)^k W(P/n) F_{d,b}(q)\right|
\le e^{-8\tau L}.
\tag{3}
$$

Here and below the sum ranges over positive integers. Indeed $n=L^3$, $j\le2\tau L$, and $C\sqrt\gamma$ can be made less than $\tau$.

The scalar function $\Phi(x)=\tau\log x-3\tau x^{1/3}$ has a unique maximum $-3\tau$ at $x=1$. Consequently there is $0< \xi< \tau/10$ such that, for all sufficiently small $c_2,\epsilon_0>0$ and all large $n$,

$$
(k/L)\log x-(3\tau-\epsilon_0)x^{1/3}
+c_2\log(x+2)\le -3\tau-5\xi-\xi x^{1/3}
\quad(x>0,\ x\notin[0.70,1.30]).
$$

This follows first on a compact subinterval by strict maximality and then at zero and infinity by the uniform negative tails. By Section 2 and the definition of $\sigma$, $|a_mg_m(q)|\le C_{\epsilon_0} e^{-(3\tau-\epsilon_0)m^{1/3}}$ for every $m$. Since $|W(x)|\le(x+2)^l$, for $l\le c_2 L$ the contribution to (3) from $m\notin[N,2N]$ is at most $e^{-(3\tau+4\xi)L}$ in absolute value, using $\sum_{m\ge1}e^{-\xi m^{1/3}}< \infty$ and the polynomial bound on $d$.


Take (2) with $\epsilon=\xi/2$ and $\delta$ small enough that on $|x-1|\le\delta$,

$$
\sigma-qx^{1/3}+\tau\log x\ge -3\tau-\xi/2 .
$$

Decrease $\gamma$ if necessary and put $c_3=\min(c_1,c_2,\tau/2)>0$. If the specified list had at most $c_3L$ sign changes, place a simple root of $W$ in each corresponding gap between consecutive nonzero samples in the scaled variable $m/n$. Use the product of these linear factors, including the empty product. All nonzero terms in (3) from this interval now have one strict sign, since $g_m(q)>0$ there. By (2) and the real asymptotic one of them alone has modulus at least $e^{-(3\tau+2\xi)L}$, even before multiplication by $d$. The outside contribution cannot cancel it. This contradicts (3). All choices were independent of the modulus and class, which proves the simultaneous assertion.

## 6. Many long blocks

There are $O(L)$ maximal strict-sign runs of each sign on $[N,2N]$, since changes of sign and zero samples are both $O(L)$ by the original note. Take $d=\lfloor\gamma' L^2\rfloor$ with fixed $\gamma'>0$ small enough. Each residue class meets at least $c_4 L$ different positive runs, because changes alternate and a single full positive run cannot give two separated positive blocks with a negative sample between them. A run of length $h$ meets at most $\min(d,h)$ classes. Therefore the sum of these minima over positive runs is at least $c_4Ld$. Runs of length below $\epsilon d$ contribute at most $C\epsilon Ld$. Choose $\epsilon< c_4/(2C)$. At least $c_4 L/2$ positive runs have length at least $\epsilon d$. The same argument works for negative runs. This proves the theorem.

Although every fixed congruence class sees both signs infinitely often, this does not assert that all integers in any such class give nonzero values. The sign argument can skip isolated zero samples.

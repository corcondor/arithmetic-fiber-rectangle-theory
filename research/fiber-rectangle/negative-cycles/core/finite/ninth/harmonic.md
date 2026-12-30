# Counting the elliptic quotients with four branch labels and complex multiplication

Original idea by Yuta Shibahara. Research developed jointly with AI. Research note, not peer reviewed.

Take $m=r+1$ and the curve $C_r$ of [the quadratic grid theorem](grid.md). Count the subsets $S=\{a,b,c,d\}\subseteq\{0,\ldots,m\}$ with $a<b<c<d$ such that

$$
 (a-c)(b-d)=2(a-d)(b-c).
$$

Denote their number by $H(m)$. Each such harmonic quadruple gives a double cover $E_S$ of the $u$-line with $j=1728$. We count distinct branch sets. Over $\mathbb C$ all the resulting elliptic curves are isomorphic.

**Theorem.** The pullbacks of the corresponding $H(m)$ holomorphic differentials to $C_r$ are linearly independent. As $m\to\infty$,

$$
 \boxed{\displaystyle H(m)=\frac{\log 2}{3\zeta(2)}m^2\log m
       +\frac{C+A(\gamma-3/2)}{2}m^2+O(m^{3/2}\log(2m)) .}
 \tag{1}
$$

Here $\gamma$ is Euler's constant, $A=2\log 2/(3\zeta(2))$ and the constant $C$ is given by the convergent integral (4) below. The logarithms are natural. The leading constant is $2\log 2/\pi^2$. The factor $1/\zeta(2)$ comes from counting coprime pairs. This use of the zeta function is separate from the cumulant calculation for the spin system.

These maps give a lower bound on the multiplicity of elliptic factors with CM in the Jacobian. Other quotients involving more branch labels may also contribute. The result gives no growth estimate for the value of $L_r$.

## 1. Independent forms

The field $\mathbb C(C_r)$ is $K_m$ by [the full-field proof](grid.md). For each harmonic quadruple the form

$$
 \omega_S=\frac{du}{\prod_{s\in S}z_s},\qquad z_s^2=u-s
$$

is the pullback of a nonzero holomorphic differential on $E_S$. It is nonzero in characteristic zero. Distinct even subsets give distinct characters of the sign-change Galois group over $\mathbb C(u)$. Applying the projection onto each character to a putative linear relation proves independence. In particular the map from the Jacobian to the product of these elliptic curves is surjective, since its pullback on invariant differentials is injective.

## 2. Exact parametrization

Subtract $a$ to start at zero. Then $d=bc/(2b-c)$ and $0<c-b<b$. Write $(c-b)/b=p/q$ in lowest terms. Thus $1\le p<q$, $b=qh$, $c=(q+p)h$, $d=q(q+p)h/(q-p)$. Since

$$
 \gcd(q(q+p),q-p)=g=\gcd(2,q-p),
$$

the smallest choice is $h=(q-p)/g$. Every quadruple is uniquely a positive integer dilation followed by a translation of

$$
 \left(0,\frac{q(q-p)}g,\frac{q^2-p^2}g,\frac{q(q+p)}g\right).
 \tag{2}
$$

The integer $g$ is two when $p,q$ are both odd, and one otherwise. Write $D=q(q+p)/g$ for the primitive width. Let $a_d$ count primitive pairs of width $d$ and $B(X)=\sum_{d\le X}a_d$. With $b_d=\lfloor m/d\rfloor$, counting translations after each dilation gives

$$
 H(m)=\sum_{d\le m}a_d\left(b_d(m+1)-\frac{d\,b_d(b_d+1)}{2}\right).
$$

The two primitive quadruples of width six account for both first occurrences at $r=5$. At $m=100$ there are 3,644 quadruples, and at $m=10^6$ there are 1,645,023,584,990. The [exact computation](harmonic.py) also checks every quadruple against direct enumeration for $m\le40$. See [output](harmonic.txt).

## 3. Primitive widths and the zeta factor

The planar region $0<p<q$, $q(q+p)\le1$ has area $V=\tfrac12\log2$ by substituting $p=tq$ and integrating $0<t<1$. Its boundary consists of finitely many arcs of bounded length. The number of integer points at scale $\sqrt X$ is $VX+O(\sqrt X+1)$. Counting only odd pairs gives $VX/4+O(\sqrt X+1)$ by using squares of side two. Both errors follow by covering the boundary with $O(\sqrt X+1)$ squares.

Let $P(X)$ count primitive pairs with $q(q+p)\le X$, and $P_o(X)$ the odd primitive ones. Möbius inversion, with divisors at most $\sqrt X$, gives

$$
 \begin{aligned}
 P(X)&=\frac{VX}{\zeta(2)}+O(\sqrt X\log(2X)),\\
 P_o(X)&=\frac{VX}{3\zeta(2)}+O(\sqrt X\log(2X)).
 \end{aligned}
$$

Indeed the density factor for the second count is
$\frac14\sum_{n\ {\rm odd}}\mu(n)/n^2=1/(3\zeta(2))$
by the absolutely convergent Euler product. Extending each main sum to infinity costs $O(\sqrt X)$. Adjust the width for odd pairs according to (2). This gives

$$
 B(X)=P(X)+P_o(2X)-P_o(X)
     =AX+O(\sqrt X\log(2X)).
 \tag{3}
$$

Consequently, for $X\ge1$,

$$
 C:=A+\int_1^\infty \frac{B(t)-At}{t^2}\,dt,\qquad
 \sum_{d\le X}\frac{a_d}{d}
 =A\log X+C+O(X^{-1/2}\log(2X))
 \tag{4}
$$

by partial summation.

## 4. The second term

For $y\ge1$ put

$$
 Q(y)=\sum_{1\le \ell\le y}(1-\ell/y)
      =\frac y2-\frac12+R(y),\qquad
 R(y)=\frac{\{y\}(1-\{y\})}{2y}.
$$

Then $R$ is continuous and $|R'(y)|\le1/y$ between consecutive integers. Counting the extra translation at zero gives

$$
 H(m)=m\sum_{d\le m}a_d Q(m/d)+\sum_{d\le m} a_d\lfloor m/d\rfloor .
$$

The second sum is $O(m\log(2m))$ by (4). For the remainder in the first sum, (3) and partial summation give

$$
 m\sum_{d\le m}a_d R(m/d)
 = A m^2\int_1^\infty R(y)y^{-2}\,dy+O(m^{3/2}\log(2m)).
$$

In detail, replacing $dB(t)$ on $[1,m]$ by $A\,dt$ incurs boundary errors of order at most $O(\sqrt m\log(2m))$ before the outer multiplication by $m$. The derivative of $R(m/t)$ has absolute value at most $1/t$ off the breakpoints. Its error is bounded by a constant times $\int_1^m t^{-1/2}\log(2t)\,dt$. After $y=m/t$, extending the integral from $m$ to infinity costs $O(1)$ including the factor $m^2$.

For an integer $N$ direct integration term by term gives

$$
 \int_1^N Q(y)y^{-2}\,dy
 =\frac12\sum_{\ell=1}^N\frac1\ell-\frac34+\frac1{4N}.
$$

Subtracting the contribution of $y/2-1/2$ and sending $N$ to infinity yields $\int_1^\infty R(y)y^{-2}\,dy=\gamma/2-1/4$. The first two terms of $Q$ contribute $m^2\sum_{d\le m}a_d/d\,/2-m B(m)/2$. Substituting (3) and (4) now gives (1).

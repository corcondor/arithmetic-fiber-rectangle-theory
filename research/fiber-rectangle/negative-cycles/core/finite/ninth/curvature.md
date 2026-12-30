# A Hamiltonian first integral modulo a prime and its Legendre polynomial

Original idea by Yuta Shibahara. Research developed jointly with AI.

The [preceding all-prime proof](../seventh/cartier.md) expresses the mod-$p$ series by a polynomial system in its $p$ residue components and studies congruences at higher precision. Here a pair of polynomials in two dependent variables selects the branch directly in characteristic $p$. We determine a first integral of that system, including its leading part at infinity. The frozen cubic at $j=1728$ features explicitly. The actual branch has a different limiting energy.

## 1. Change of independent variable

For the original $W=x+W^2W'-2xW(WW')'$ put $D=W\partial_x,\ V=DW,\ r^2=x,\ u=(1-V)/r$. The equation is $2xDV=x-W(1-V)$. Thus

$$
 Du=-1/(2r),\qquad v=\frac{dr}{du}=-W,\qquad \frac{dv}{du}=2r-2ur^2.
$$

Calculations at $u=\infty$ use $s=1/u$ as local parameter. The map $r\mapsto s=r/(1-V)$ starts with $r$, so the inverse exists formally. Set $a=ur,\ b=uv,\ t=s^2$. Then $a\in1+t\mathbb Z[[t]]$ and $b=-s(a+2ta')$ with the prime on $a$ denoting $d/dt$. We have

$$
 \begin{aligned}
 a_0&=1,\qquad
 a_n=-n(2n-1)a_{n-1}-\sum_{i=1}^{n-1}a_i a_{n-i},\\
 x&=t a^2,\qquad W(ta^2)=t(a+2ta').
 \end{aligned} \tag{1}
$$

Indeed $r=s a(s^2)$, so $d^2r/du^2=\sum_{n\ge0}(2n+1)(2n+2)a_ns^{2n+3}$. Compare with $2s(a-a^2)$. The first coefficients of $a$ are $1,-1,5,-65,1665$. In any odd characteristic the series $a$ is a polynomial **exactly at 5**. A polynomial of degree $d>1$ would have a nonzero leading square at degree $2d>d+1$. Degree one forces $5=0$, and $1-t$ then satisfies (1).

## 2. A pair of equations and degree bounds

Let $p\ge5$ be prime. Over $\mathbb F_p$ put

$$
 \delta=\partial_u+v\partial_r+2r(1-ur)\partial_v,\qquad
 K=\delta^p r,\quad M=\delta^p v .
$$

Here powers denote composition. By the binomial formula $\delta^p$ is a derivation. It kills $u$ and sends $r,v$ to $K,M$. This is the vertical derivation obtained by lifting $\partial_u$ and taking its $p$th power, since $\partial_u^p=0$ on the base. Along (1) both polynomials vanish because $(d/du)^p=0$ on $\mathbb F_p((s))$.

In $(s,a,b)$ the derivation is

$$
 \delta s=-s^2,\qquad \delta a=b+sa,\qquad
 \delta b=2a(1-a)+sb.
$$

In these variables $K_*=K/s=\delta^p a,\ M_*=M/s=\delta^p b$ are polynomials. At $s=0$ we obtain the autonomous derivation

$$
 D_0=b\partial_a+2a(1-a)\partial_b .
$$

At the equilibrium $(a,b)=(1,0)$, the Jacobian of $(K_*,M_*)$ is $J^p$ for $J=\left(\begin{smallmatrix}0&1\\-2&0\end{smallmatrix}\right)$. Indeed the first-order part of each iterate of the vector field at its zero is obtained by multiplying by $J$ once more. Thus the determinant is $2^p=2$ in the field. The two equations select a unique pair of formal series with those initial values, since each next coefficient solves a system with this same invertible matrix.

**Degree bound for $W$.** The degree of $W\bmod p$ over $\mathbb F_p(x)$ is at most

$$
 \frac{p-1}{2}\left\lfloor\frac{p+3}3\right\rfloor+
 \frac{p+1}{2}\left\lfloor\frac{p+2}3\right\rfloor .
 \tag{2}
$$

To prove this, view $K,M$ as polynomials in $u,v$ over $\mathbb F_p(r)$. Their Jacobian with respect to $r,v$ at fixed $u$ on the branch is invertible by the preceding rescaling. We have $\delta K=M$ and $\delta M=(2-4ur)K$ by commutation of $\delta$ with $\delta^p$. So on the branch the $u$ column of the Jacobian equals $-v$ times the $r$ column minus $2r(1-ur)$ times the $v$ column. Since $v=-s^2+O(s^4)$, the columns for $u,v$ are independent too.

For weights $(2,0,1)$ on $(u,r,v)$, each application of $\delta$ increases weight by at most one. Hence the $u$ degrees are at most $(p-1)/2,(p+1)/2$ respectively. Weights $(0,2,3)$ likewise bound the $v$ degrees by $\lfloor(p+2)/3\rfloor,\lfloor(p+3)/3\rfloor$. Remove the polynomial gcd over $\mathbb F_p(r)$, which cannot vanish on this branch by independence of the columns. The resultant in $u$ is nonzero, annihilates $v$, and its degree in $v$ satisfies (2) by the two degree bounds and the Sylvester determinant. Finally $v=-W(r^2)$ generates a subfield over $\mathbb F_p(x)$ of $\mathbb F_p((x))$ in which $x$ has no square root. Adjoining $r$ doubles the degrees of both the ground and generated fields, so the bound passes to $W$.

## 3. A canonical polynomial first integral

Use the mechanical energy and Lagrangian

$$
 H=v^2/2-r^2+2ur^3/3,\qquad
 \mathcal L=v^2-H .
$$

The time dependent energy satisfies $\delta H=2r^3/3$. In contrast the following polynomial is constant under the derivation modulo $p$:

$$
 \boxed{\ I_p=vK-\delta^{p-1}\mathcal L,\qquad
 \partial_v I_p=K,\quad\partial_r I_p=-M,\quad\delta I_p=0.\ } \tag{3}
$$

For an elementary proof introduce an action variable $S$, a derivation $T=\delta+\mathcal L\partial_S$ and a one-form $\Theta=dS-v\,dr+H\,du$. Both $\Theta(T)$ and the contraction of $d\Theta$ with $T$ vanish by Hamilton's equations. Thus the Lie derivative $\mathcal L_T\Theta$ vanishes. The identity $\mathcal L_T^p=\mathcal L_{T^p}$ follows by the binomial formula on products and commutation with exterior differentiation, first on functions and their differentials and hence on all forms. Since $T^pS=\delta^{p-1}\mathcal L$ and $\Theta(T^p)=-I_p$, Cartan's formula gives

$$
 dI_p=\iota_{T^p}d\Theta=-M\,dr+K\,dv+(K H_r+M H_v)\,du.
$$

Evaluation on $T$ proves the last assertion of (3). This construction specifies the additive ambiguity from $p$th powers that ordinary partial derivatives would leave.

**Value on the original branch.** Let $m=(p-1)/2$ and $\mathcal C_j\sum c_n t^n=\sum_{k\ge0}c_{pk+j}t^k$. Then

$$
 \boxed{\ I_p\big|_{(1)}=
 \left(\frac{t}{3}\,\mathcal C_m(a^3)(t)\right)^p.\ } \tag{4}
$$

Indeed on this branch $K=0$ and $\mathcal L=(rv)'/2+ur^3/3$, where now the prime means $d/du$. The total derivative disappears after another $p-1$ derivatives. On $u^{-d}$ the operator $-(d/du)^{p-1}$ gives zero unless $d\equiv1\bmod p$, when it gives $u^{-d-p+1}$ by Wilson's identity. In $ur^3=t\,a(t)^3$ the term with index $n$ of $a^3$ has $d=2n+2$. The surviving indices are $n=pk+m$, which gives (4). A first integral in characteristic $p$ can therefore vary with $t^p$ along a formal trajectory.

## 4. The frozen cubic controls the boundary at infinity

Put $h=u^2H=b^2/2-a^2+2a^3/3$, $A=1+6h$, $\ell=\lfloor(p-1)/6\rfloor$. For the Legendre polynomial $P_\ell$, normalized by $P_\ell(1)=1$, the exact identities at $s=0$ are

$$
 \begin{aligned}
 D_0^p&=\mathfrak h_p(h)D_0,\\
 \mathfrak h_p(h)&=[z^{p-1}]\left(2h+2z^2-\frac43z^3\right)^m
                  =2^m P_\ell(1+6h).
 \end{aligned} \tag{5}
$$

The coefficient in (5) is the Hasse invariant in the displayed cubic coordinates, with the differential $da/b$. For nonsingular fibers over $\mathbb F_p$ it agrees modulo $p$ with the Frobenius trace. Indeed, write $f(z)=2h+2z^2-4z^3/3$. The point count, including infinity, is $p+1+\sum_{z\in\mathbb F_p}\chi(f(z))$ with the quadratic character extended by zero. Euler's criterion replaces the character by $f^m$ modulo $p$ and the power sums leave just minus the indicated coefficient, since $3m<2(p-1)$.

**Proof of (5).** Work in the rational function field $F=\mathbb F_p(a,b)$, with $k=\mathbb F_p(h,a^p,b^p)$ as constants. Since $b=b^p/f(a)^m$ and $D_0a=b\ne0$, $F=k(a)$ has degree $p$ over $k$. Its basis is $1,a,\ldots,a^{p-1}$. The kernel of $D_0=b\,d/da$ is exactly $k$. As a derivation $D_0^p=C D_0$, and commutation gives $C\in k$. On the image of $D_0$ the map $D_0^{p-1}$ acts by $C$, and its image is contained in that of $D_0$. Its trace is therefore $(p-1)C=-C$.

For $\partial=d/da$, each $\phi\partial^j$ with $0\le j<p-1$ has trace zero. Only the basis coefficient $\phi_j$ can contribute and the sum of the falling factorials of degree $j$ over the field is zero. At $j=p-1$ the trace is $-\phi_{p-1}$. The top term of $D_0^{p-1}$ is $b^{p-1}\partial^{p-1}$, so $C$ is the basis coefficient at $a^{p-1}$ of $f(a)^m$. Reduction by $a^p\in k$ introduces no further term there because $3m<2p-1$. This proves the first equality and the coefficient formula.

To obtain the Legendre polynomial, expand

$$
 \mathfrak h_p(h)/2^m=
 \sum_{k=0}^{\ell}
 \frac{m!}{k!(2k)!(m-3k)!}\left(\frac{4h}{9}\right)^k .
$$

The ratio of consecutive coefficients at powers $k+1$ and $k$ is $-3(k+1/6)(k+5/6)/(k+1)^2$ modulo $p$, since $m\equiv-1/2$. The pair $(-\ell,\ell+1)$ is $(1/6,5/6)$ in some order. Hence the result equals $\sum_{k=0}^{\ell}\binom\ell k\binom{\ell+k}k(3h)^k=P_\ell(1+6h)$, using the binomial expansion of the Legendre polynomial.

**Leading part of (3).** The scaled expression $I_*=I_p/s^2$ is polynomial in $s,a,b$ by (3) and the identity $\delta(s^2F)=s^2(\delta-2s)F$. Its value at $s=0$ for $p\ge7$ is

$$
 \boxed{\ I_*(0,a,b)=
 \frac{2^m (A^2-1)}{6\ell(\ell+1)}P_\ell'(A).\ } \tag{6}
$$

Indeed the gradient in $a,b$ is $\mathfrak h_p(h)$ times the gradient of $h$ by (3) and (5). The displayed expression has that gradient by the Legendre equation $((A^2-1)P_\ell')'=\ell(\ell+1)P_\ell$. Both polynomials vanish at $(0,0)$. With weights $2,3$ on $a,b$, the left side has weight at most $p+5$ by (3) because each $D_0$ increases weight by at most one. The right side has weight at most $6(\ell+1)\le p+5$. Since $p+5<2p$, no nonconstant $p$th powers can occur in their difference. At $p=5$ the formula instead reads $I_*(0,a,b)=2^m(h+a^5/3)$. The only possible extra monomial is $a^5$ and its coefficient is fixed by (4) at $(1,0)$.

## 5. The CM fiber and the actual trajectory

At fixed $h$ the substitution $z=2a-1$ gives $b^2=-(z^3-3z-2A)/6$. Its nonsingular fibers have $j=1728/(1-A^2)$. The midpoint $h=-1/6$ gives $A=0$ and $j=1728$ with the order-four symmetry $(z,b)\mapsto(-z,\sqrt{-1}\,b)$. Translating the variable in (5) by $1/2$ preserves its selected coefficient modulo $p$ since $\binom{j}{p-1}=0$ in the field for $p\le j\le3m$. At this energy $f(z+1/2)=z-4z^3/3$. Consequently

$$
 \mathfrak h_p(-1/6)=
 \begin{cases}
  0,&p\equiv3\pmod4,\\
  \binom{m}{m/2}(-4/3)^{m/2}\ne0,&p\equiv1\pmod4 .
 \end{cases}
$$

The original branch tends formally to $(a,b)=(1,0)$ and $h=-1/3$. Here $A=-1$ is a singular fiber and (5) gives $2^m(-1)^\ell=(-2)^m\ne0$ because $\ell\equiv m\bmod2$. Thus the CM test governs a specific energy slice of the auxiliary cubic. It gives no criterion so far for the vanishing of $L_n$ or for a prime to be good in the [single-bracket test](../eighth/README.md). In particular both 23 and 59 pass that test while 7 fails it, although all three primes are $3\bmod4$.

[Exact checks](curvature.py) and [output](curvature.txt) use ordinary integer polynomial arithmetic, with independent point counts for the cubic at $A=0$.

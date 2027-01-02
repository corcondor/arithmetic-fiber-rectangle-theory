# A forced cubic and its singular initial data

Yuta Shibahara (corcondor) and AI, 2 January 2027. Unrefereed.

This proof continues [the residue argument](../orbittrace/README.md). It counts finite nonzero poles on **all reduced horizontal components together**. It does not presume that the distinguished solution has a prescribed algebraic degree. The subsequent [second chart](scale.md), [residue equations](recovery.md) and [bound on the first discrepancy](bound.md) use this count.

## 1. The system in two coordinates

Let $k=\overline{\mathbb F}_p$, $p\ge13$ prime, $f=\lfloor p/6\rfloor$. Consider
$$
 \rho'=v,\qquad v'=2\rho-2u\rho^2,\qquad
 \mathcal D=\partial_u+v\partial_\rho+(2\rho-2u\rho^2)\partial_v.
$$
Take the horizontal solutions of $\mathcal D^p\rho=\mathcal D^p v=0$ as in [Branches, pp. 11–17](../branches/branches.pdf). Each determination over $k(u)$ has $\partial_u^p=0$. This follows from the complete local description at infinity. In the ramified case $u=1/q+t$ with $q$ a series in $t^p$ and $du=dt$. The fields are separable over $k(u)$. See below for a useful strengthening to the defining equations themselves.

Locally adjoin a fifth root of $u$ and put
$$
 \tau=\tfrac57 u^{7/5},\qquad
 \rho=A X+B,\qquad A=-3u^{-1/5},\quad B=\frac1{2u}-\frac3{50u^3}.
$$
Use a dot to denote $d/d\tau$. Then
$$
 \ddot X=6X^2+g(\tau),\quad
 g=-\frac{Q(u^2)}{3750u^{28/5}},\quad
 \ddot g=-\frac{2P(u^2)}{3125u^{42/5}},
 \tag{1}
$$
$$
 P(z)=1250z^2-9375z+14553,\qquad Q(z)=625(z-1)^2+266 .
$$
Indeed $2A'\tau'+A\tau''=0$, $-2uA=6(\tau')^2$, $A''/A=2-4uB$ and $g=(2B-2uB^2-B'')/(A(\tau')^2)$. At nonzero time the root is just a choice of local coordinate. There is no degree multiplier of five. At zero the auxiliary extension is used only in valuation arguments. The $p$-basis $\tau$ gives $\partial_\tau^p=0$.

The order-six resonance $\ddot g=0$ at a Laurent pole is classical in characteristic zero. Compare [Kruskal, Joshi and Halburd, equations (2.17)–(2.19)](https://www.ucl.ac.uk/~ucahrha/Publications/Pond-97.pdf#page=16). Our $g$ is not a linear function, and we do not claim the Painlevé property. The second polynomial $Q$ enters via a different resonance in positive characteristic.

For $\tau_c=\tfrac57 u_c^{7/5}$, $z=u_c^2$, define the formal series
$$
 G(t)=\tau_c^4 g(\tau_c(1+t))=
 -\frac{(5/7)^4}{3750}
 \left(625 z^2 (1+t)^{-8/7}
       -1250z(1+t)^{-18/7}+891(1+t)^{-4}\right).
 \tag{2}
$$
Root extraction with constant 1 defines the series in characteristic $p$, without dividing by arbitrary factorials. $G_i=[t^i]G$. In particular $G_0$ is a nonzero scalar times $Q(z)$ and $G_2$ a nonzero scalar times $P(z)$. At each simple nonzero root of $Q$, $G_1\ne0$.

## 2. Simplicity of the horizontal equations

We will count actual determinations, not just scheme lengths. At a fixed generic time a solution over a field or over its dual numbers is equivalent to an exact Taylor solution in the time increment $\epsilon$ modulo $\epsilon^p$. The truncated Taylor recurrence determines all coefficients below $p$, and the two final compatibility conditions are the two horizontal equations. For a change of time with nonzero derivative this description is unchanged, by the polynomial substitution in that local ring. All rescalings used below are invertible on the generic fiber.

**Lemma.** Every horizontal solution is simple over $k(u)$.

Test at each of the determinations over infinite time. At the zero solution and the distinguished integral solution use the invertible stationary Jacobians of [Branches, pp. 11–12](../branches/branches.pdf). At a pole, use the centered coordinates of pp. 13–17 there, here denoted by $q,t,w=t^p$ and $c=t|_{\epsilon=0}$. The normalization of the center has nonzero derivative in its translation parameter, by the calculation with reduction $-6$ on p. 13. It therefore also fixes the center over dual numbers. The folded equations other than row 6 uniquely solve for the normalized coefficients given $q,w$, by the simple derivative of the Hasse polynomial and the triangular equations. For $q\ne0$ the final row is equivalent to the energy equation there, with nonzero $q$ derivative at $(q,w)=(0,0)$ by p. 17. The relevant Jacobians thus remain invertible in the local field, and all the divisions used in passing to the energy equation are by generically invertible elements. For a first variation at fixed time, $\delta w=\delta(c^p)=0$, hence $\delta q=0$. The relation $u=1/q+c$ forces $\delta c=0$. All coordinate variations vanish. An invertible Jacobian over a field extension is already invertible over the original solution field. This proves the lemma.

## 3. Why even the second congruence class reduces to a cusp

Suppose $u^3\rho$ or $u^4v$ is unbounded above a finite time. This is equivalent to unboundedness of $\tau^2 X$ or $\tau^3\dot X$ by the triangular transformation, whose diagonal entries after scaling are nonzero constants. Choose $\lambda$ of positive valuation so that $\lambda^2\tau^2 X,\lambda^3\tau^3\dot X$ are integral and at least one is a unit. Use the Taylor trajectory in time $\tau+\epsilon$,
$$
 R=\epsilon/(\lambda\tau),\qquad Z=(\lambda\tau)^2\widehat X,\qquad
 Z''=6Z^2+\lambda^4 G(\lambda R),\quad R^p=0,
 \tag{3}
$$
where the two primes are now in $R$, and $u_c=u$ in (2). The coefficients are integral from the recursion. Set $h=\overline Z'{}^2-4\overline Z^3\in k$ in the reduction.

We recall two elementary cubic identities. For $Y^2=4X^3+2aX+h=F$ and $\partial X=Y,\partial Y=6X^2+a$, put $H=[X^{p-1}]F^{(p-1)/2}$ and $J=[X^{p-2}]F^{(p-1)/2}$. Then $\partial^p=H\partial$, as in [Cusp pp. 11–12](../cusp/cusp.pdf). It is a polynomial identity, hence valid also over rings with nilpotents: prove it first on the generic smooth cubic with indeterminate coefficients and then specialize, eliminating $h=Y^2-4X^3-2aX$. The two coefficients also occur in [Voloch, §2](https://matwbn.icm.edu.pl/ksiazki/aa/aa79/aa7911.pdf#page=2).

For a nonconstant exact cubic trajectory over a field in the truncated ring the coefficient $[R^{p-1}]X(R)$ is $J$. Indeed the coefficient computed by the triangular Taylor construction is polynomial in the initial data and $a$. For initial $Y\ne0$ pull back $X\,dX/Y=X F^{(p-1)/2}dX/Y^p$. In computing the coefficient at $R^{p-1}$, terms $X^j dX$ with $j\ne p-1$ are exact in this degree range. The remaining term gives $Y(0)^p$ before division by $Y(0)^p$, by the formal change of local variable. This argument uses only coefficients through $p-1$ of $X$ but uses its differential at order $p-1$. To make the polynomial version precise, compare through $R^{p-2}$ with the ordinary truncated Taylor polynomial of the cubic vector field. At order $p-1$ its derivative is zero, whereas the Taylor coefficient of $Y$ is $-HY(0)$. The pulled-back differential thus has coefficient $[R^{p-1}]X(R)+H X(0)$. Consequently
$$
 [R^{p-1}]X(R)=J-HX(0).
$$
The polynomial identity extends to $Y(0)=0$. On a nonconstant exact trajectory $H=0$ over a field, which is the case needed below. For the homogeneous family with parameter over a domain the same formula applies.

Suppose $h\ne0$. If $p=6f+1$, the reduction has $H=\binom{3f}{2f}4^{2f}h^f\ne0$, contrary to (3) since $d^p/dR^p=0$ and its vector field has at least one unit coordinate. If $p=6f+5$, the reduced $H$ is zero but
$$
 J=\binom{3f+2}{2f+1}4^{2f+1}h^{f+1}\ne0 .
$$
In (3) reduce modulo $\lambda^5$. This is an autonomous cubic with $a=\lambda^4 G_0$ and constant energy lifting $h$. The only possible term of $H$ modulo $\lambda^5$ is
$$
 \frac{(3f+2)!}{(2f+1)!\,1!\, f!}\,4^{2f+1}\,2\lambda^4 G_0\,h^f
$$
with the exponents determined by $3i+1=p-1$. Since the vector field is nonzero after reduction, the Hasse identity forces $\overline G_0=0$. Also differentiate $Z'^2-4Z^3-2\lambda^4G(\lambda R)Z$ in (3). The coefficient at $R^{p-1}$ of a derivative is zero. Dividing out $-2\lambda^5$ and reducing gives $\overline G_1 J=0$. This is impossible: $Q$ has discriminant $-2^3 5^4\cdot7\cdot19$, its constant term is $3^4\cdot11$, and here $p\equiv5\bmod6$. In particular $G_0,G_1$ have no common zero even when $u$ tends to zero.

In either congruence class $h=0$. Triangular uniqueness on the smooth part of that cusp gives
$$
 \overline Z=(R+c_0)^{-2},\qquad c_0\ne0 .
$$

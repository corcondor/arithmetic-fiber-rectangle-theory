# Using every finite pole in the test for a first discrepancy

Yuta Shibahara (corcondor) and AI. Unrefereed, 2 January 2027.

**Theorem.** For every prime $p\ge13$, $f=\lfloor p/6\rfloor$, and $r\in\mathbb F_p\setminus\{0,-1\}$ use the first ordinary discrepancy $j(r)$ of [the previous height argument](../orbittrace/height.md). Then
$$
 j(r)<\infty\quad\Longrightarrow\quad
 j(r)\le\frac{p^2-1}{6}-1-2f .
 \tag{13}
$$
For $6r+1=0$ one may in addition subtract $\sum_{i\ge2}(i-1)N_{2i}$, where $N_{2i}$ counts the pole labels detected first at order $2i$ of [the residual at infinity](../orbittrace/local.md). Identically zero residuals do not enter the sum. The previous paper subtracted $f$ from the two-weight integer bound. This paper saves another $2f$. Neither a determination of the global group nor a label computation is needed for (13).

## 1. The part already controlled

Recall the notation $s=1/u$, $a=u\rho$, $b_0=uv$ and
$$
 \mathcal L_z=\partial_u^3+(v/\rho)\partial_u^2+
 (2-(v/\rho)^2)\partial_u+4z\rho,\quad
 D_z=\det\mathcal L_z,\quad H(z)=a^p D_z/s^2 .
$$
The determinant is over the field of $p$th powers. Use $H(r)$ on the marked component and the choices on the other components as in [the previous proof, §§2–3](../orbittrace/height.md). They are nonzero sections under the finiteness hypothesis. At every point subtract from the order of the selected $H$ the minimum order of the lattice monomials of
$$
 T_3=\{(x,y,z)\ge0:x+2y+3z\le5p-2,\quad x-y-z\le-(p+2)\}.
$$
The resulting quantities are nonnegative. Their sum over all points of all reduced nontrivial horizontal components is at most $V=p(p^2+p-5)/3$ by the two-weight and mixed-volume argument. The marked point accounts for $(2j(r)+1)p-2$, and the $f$ pole points at infinity account for at least $(2p-2)f$, with the additional $2p\sum_{i\ge2}(i-1)N_{2i}$ when using the stronger version. All of this also holds when the marked component is rational.

## 2. The determinant at finite nonzero time

At a pole over $\alpha\ne0$ take the notation of [the chart](chart.md), and let $m$ be the index over that time. In the normalized valuation $s$ is a unit and $a,b_0$ have orders $-2m,-3m$. The minimum order is $-(5p-2)m$, attained at the monomial $a^{(5p-5)/2}b_0$. Since $\nu b=m$, the quantity to estimate is
$$
 \nu\det(b^3\mathcal L_z)-2m .
 \tag{14}
$$
In this expression the scaled determinant means $b^{3p}D_z$, with $b$ held scalar in the **Taylor matrix**, not a change of the derivation on the coefficient field.

Extend scalars so that the operator acts on $T^p=1$ via the Taylor isomorphism. Explicitly the map sends a function to its Taylor jet, and is invertible by using the $p$-basis $u$ and translating the basis $1,u,\ldots,u^{p-1}$ to the nilpotent increment. Our $\epsilon$ is the corresponding increment of $\tau$ and its linear term is invertible generically. In this representation
$$
 b\partial_u=\tau_c^{-1}u_c^{2/5}(1+bT)^{2/7}\partial_T,\qquad
 b^2\widehat\rho=
 -3u_c^{-1/5}(1+bT)^{-1/7}\frac{U}{\tau_c^2T^2}
 + b^2 B(u_c(1+bT)^{5/7}).
$$
Here $B(u)=1/(2u)-3/(50u^3)$. The second expression is a unit at $b=Y=0$, as $T$ and $u_c$ are units. Grade by row displacement modulo $p$. In $b\partial_u$ the term $b^aY^d$ has displacement $a+6d-1$, and in $b^2\widehat\rho$ it has displacement $a+6d-2$ by (5). Differentiating the latter in the Taylor ring and dividing by it shows that $b\widehat{v/\rho}$ has displacement $a+6d-1$. These statements persist for products since the displacements add. In particular the scalar factor $2b^2$ in front of $b\partial_u$ is consistent with the grading.

It follows that an entry in row $i$, column $j$ of the scaled operator uses only terms with $a+6d\equiv i-j+3\bmod p$. The constant input gives just $4zb(b^2\widehat\rho)$, so the determinant satisfies
$$
 a\ge1,\qquad a+6d\equiv0\bmod p
 \tag{15}
$$
for every monomial. Coefficients involving $u_c$ are integral. This is valid before substituting the particular series for $b,Y$.

* For the ordinary scaling, $\nu Y\ge6m$, so (15) gives at least $pm$ in the determinant and $(p-2)m$ in (14).
* At a nonmerged extra point, $m=e=(p+1)/6$, $\nu Y=1$. We have $6(ae+d)=ap+a+6d$. Thus $ae+d$ is a positive multiple of $p$, giving at least $p-2e$ in (14).
* At the merged point, $p=227$, $m=39$, $\nu Y=7$. Now $6(39a+7d)=227a+7(a+6d)$. The positive multiple $39a+7d$ of 227 cannot be 227: reduction modulo 7 would require $a\equiv6\bmod7$, whereas $1\le a\le5$. Thus (14) is at least $2p-78=(p-2)+(p-2e)$.

## 3. Sum and round

By the [ordinary multiplicity count](chart.md) and [exceptional parametrization](scale.md), the total contribution from finite nonzero times is at least
$$
 4f(p-2)+\mathbf1_{p\equiv5\bmod6}\,4(p-2e).
$$
Indeed at 227 one ordinary sheet is lost at each of the two signed merged times, exactly compensated by the last part of (15). A double root of $P$ at 2689 is counted with multiplicity two. There is no such term for $Q$ in the first congruence class even at 37.

Adding this expression to the two bounds at infinity and solving for $j(r)$ before rounding gives the right side of (13) plus
$$
 \begin{cases}
 (5p+1)/(6p),&p\equiv1\bmod6,\\
 (p-15)/(6p),&p\equiv5\bmod6 .
 \end{cases}
$$
Both are in $(0,1)$. The additional contribution for the third candidate divides exactly by $2p$. This proves the theorem. See also [symbolic verification](transformation.py).

For example at 181 the old two-weight cutoff was 5489, the infinity-only cutoff 5459, and (13) gives 5399. The 29 fourth-order and one sixth-order detections give 5368. These are upper bounds for a *finite* first discrepancy. They do not locate it and do not decide the nonvanishing conjecture for the integer $L_m$.

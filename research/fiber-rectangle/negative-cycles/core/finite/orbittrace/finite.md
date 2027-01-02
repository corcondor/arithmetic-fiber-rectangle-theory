# Where the finite poles can lie

Yuta Shibahara (corcondor) and AI. Unrefereed, 2 January 2027.
Use the main component and notation of [the local calculation](local.md). Here $p=6f+1\ge13$. Assume $p\ne2689$ in statements about the two distinct finite nonzero squared times. We prove the multiplicity bounds needed in [the global argument](global.md).

## 1. Statement

Define
$$
 P_6(z)=1250 z^2-9375z+14553 .
$$
Its discriminant is $3^2 5^4\cdot2689$, and $14553=3^3 7^2\cdot11$. Write $z_1,z_2$ for its roots in $k$ and take $\alpha_i^2=z_i$.

* Every pole of $\rho$ at a finite **nonzero** time lies above $\pm\alpha_i$. For either sign, writing $\alpha$ for the time, the polar part pulled back from the base is
$$
 -\frac{3}{\alpha (u-\alpha)^2}+\frac{9}{5\alpha^2(u-\alpha)} .
 \tag{1}
$$
The difference is integral on the normalization. The sum $m_i$ of ramification indices of these poles over $+\alpha_i$ is at most $f$, and equals the corresponding sum over $-\alpha_i$.
* Above zero both $U_*=u^3\rho$ and $V_*=u^4v$ are integral. At a point of ramification index prime to $p$, the residue pair is $(0,0)$ or $(-6,18)$.
* Write $\delta$ for the sum of the indices of the latter **tame** points. If $97$ is a nonsquare in the prime field, then $\delta\le1$. If the third candidate $r=-1/6$ is a constant root and $Z^3-6Z^2-4Z+4$ has no prime-field root, then $\delta=0$.
* Section 5 gives a separate obstruction for any nonzero pole in the presence of that candidate.

The main component is separable over the time line and its derivation satisfies $\partial^p=0$, by the expansion of the marked point. All arguments below are in a completed algebraic closure of the relevant local field. Use $\nu$ for an extension of its valuation.

## 2. A blow-up and a choice of centre

Suppose $u$ tends to a finite value and at least one of $u^3\rho,u^4v$ is unbounded. Choose $\lambda$ of positive valuation so that $\lambda^2 u^3\rho,\lambda^3u^4v$ are integral and at least one is a unit. Write $\widehat\rho$ for the Taylor trajectory modulo $\epsilon^p$, with time $u+\epsilon$. It solves the two first-order equations, including their last coefficient, by $\partial^p=0$. In the variable $R=\epsilon/(u\lambda)$,
$$
 A=\lambda^2u^3\widehat\rho,\qquad
 A''=2\lambda^2u^2 A-2(1+\lambda R)A^2.
$$
The initial data and hence all coefficients are integral. Modulo the maximal ideal put $X=-\overline A/3$. Then $X''=6X^2,\ X'^2=4X^3+h$. The latter constant lies in $k$ since the kernel of differentiation in $k[R]/(R^p)$ is $k$.

The standard cubic Hasse identity used in [Cusp, pp. 11–12](../cusp/cusp.pdf) forces $h=0$. To recall the argument when $h\ne0$, the invariant derivation on the smooth cubic has $p$th power equal to $[X^{p-1}](4X^3+h)^{(p-1)/2}$ times itself. This scalar is $\binom{3f}{2f}4^{2f}h^f\ne0$. Applying the derivation $p$ times to the two coordinate functions along the truncated solution gives zero, whereas the vector of first derivatives is nonzero. For $h=0$ the nontrivial initial pair is on the smooth part of the cusp. By the initial data and triangular uniqueness,
$$
 \overline A=-3/(R+c_0)^2,\qquad c_0\in k^\times .
$$

Let $b=\lambda B$ with residue of $B$ equal to $c_0$, and set
$$
 u_c=u/(1+b),\quad z=u_c^2,\quad t=b+\epsilon/u_c,\quad
 T=t/b,\quad T^p=1,\quad U=t^2u_c^3\widehat\rho .
$$
Thus $\overline U=-3$. Impose $[T^{p-1}]U=0$ in the basis $1,\ldots,T^{p-1}$. This is possible by Hensel's lemma. Indeed before specializing $B$ the reduction is $-3T^2/(T-1+c_0/B)^2$ and the derivative of the indicated coefficient is $-6/c_0$ at $B=c_0$. The Euler equation becomes
$$
 (\theta-2)(\theta-3)U-2zb^2 T^2 U+2(1+bT)U^2=0,
 \qquad\theta=T\partial_T .
 \tag{2}
$$

## 3. The two resonances

Let $Y=[T^6]U$, of positive valuation unless zero. Solve the rows of (2) other than $6,p-1$, imposing the chosen centre, near $U=-3$. The diagonal entries at $b=Y=0$ are $(j-6)(j+1)$. Thus all coefficients and the two remaining residuals are series in $b,Y$ with polynomial coefficients in $z$. Every monomial $b^aY^d$ in row $j$ has $a+6d\equiv j\bmod p$, by recursive multiplication and $T^p=1$. This grading argument requires no nontrivial $p$th roots of unity.

The coefficient of $Y^f$ in row $p-1$ is nonzero. To prove this, set $b=0$ and compute through weight $6f=p-1$. No term has wrapped at these weights. If the coefficient vanished, the unwrapped autonomous solution with coefficient 1 at weight 6 would solve every row through $p-1$ (row 6 is free). In an ordinary Laurent parameter $y$ put $X=-U(y)/(3y^2)$ using that truncation. We would have
$$
 X''=6X^2+O(y^{p-4}),\qquad
 X'^2=4X^3+h+O(y^{p-6}),\qquad h=28/3 .
$$
For the energy equality differentiate the left difference. Its derivative is $O(y^{p-7})$, and the only possible constant of differentiation between exponents $-6$ and $p-7$ is degree zero. The value comes from $X=y^{-2}-y^4/3+\cdots$. The coefficient at $y^{-2p-1}$ in $(4X^3+h)^{(p-1)/2}X'$ is $-2\binom{3f}{2f}4^{2f}h^f\ne0$ since terms $X^jX'$ for $j\ne p-1$ are exact derivatives in this range. On the other hand the expression is $X'^p+O(y^{-2p})$, giving zero there. This proves the claim.

If $\nu Y<6\nu b$, the term $Y^f$ has strictly smaller valuation than every other possible term in the row $p-1$. Indeed for $d<f$ one needs $a\ge6(f-d)$, and for $d\ge f$ the assertion is immediate. This contradiction gives $E=Y/b^6$ integral. After substitution and division of row $j$ by $b^j$, the system is in powers of $b^p$, polynomial in $z,E$ at each order.

Write $a_j$ for the expanded coefficients at $b^p=0$ in the ordinary parameter $t$. We have $a_0=-3,a_6=E,a_{p-1}=0$ and for the nonresonant rows
$$
 (j-6)(j+1)a_j
 =2z a_{j-2}-2\sum_{i=1}^{j-1}a_i a_{j-i}
                    -2\sum_{i=0}^{j-1}a_i a_{j-1-i}
 \tag{3}
$$
with negative indices zero. In row 6 the left side minus right side is $-3P_6(z)/3125$, by the five preceding rows. See [the symbolic check](jets.py). Thus $u=0$ cannot have been the limiting time in this unbounded case. For a nonzero limiting time $\alpha$, $\alpha^2$ must be one of the two roots, and simplicity gives $u_c-\alpha=O(b^p)$. Since $u=u_c(1+b)$, $b\sim(u-\alpha)/\alpha$. Evaluating at $T=1$ gives (1) with an integral remainder by $a_1=9/5$.

Denote the row $p-1$ left side minus right side at $b^p=0,\ z=\alpha^2$ by $H_\alpha(E)$. The argument above proves it has degree exactly $f$. Each root $E_0$ of multiplicity $l$ accounts for at most $l$ determinations of the pole. Indeed keep $u$ as parameter and put $b=u/u_c-1$. The divided row 6 solves uniquely for $u_c$ at $(u,E)=(\alpha,E_0)$ since its partial derivative is $-6\alpha P_6'(\alpha^2)/3125\ne0$. At $u=\alpha$ this solution is identically $\alpha$ in $E$. Hence the divided row $p-1$ specializes exactly to $H_\alpha(E)$ there. Weierstrass preparation gives a polynomial of degree $l$ near $E_0$. The data $(u,u_c,E)$ recover the entire Taylor pair, so distinct embeddings give distinct solutions. Over $k((u-\alpha))$ the number of embeddings at each point is its ramification index, since the extension is separable and the residue field algebraically closed. Thus $m_i\le f$. Time reversal gives the equality for opposite times.

## 4. Above zero

The preceding argument gave integrality. For $u\partial$ the scaled coordinates satisfy
$$
 \mathcal Y=(u,\ 3U_*+V_*,\ 4V_*-2U_*^2+2u^2U_*).
$$
At a tame point take a uniformizer $y$ with $u=y^e$. Reduction annihilates $u\partial=y\partial_y/e$ on integral elements, so the residue pair is stationary as stated. Further, $(u\partial)^p=u\partial$ on the field by the $p$-basis $u$. At the stationary point $u=0,U_*=-6,V_*=18$ the Jacobian of the last two equations of $\mathcal Y^p-\mathcal Y$ with respect to $U_*,V_*$ equals $M^p-M$ for
$$
 M=\begin{pmatrix}3&1\\24&4\end{pmatrix}.
$$
Here powers of $\mathcal Y$ mean powers of the corresponding derivation. The eigenvalue discriminant is $97$. If nonsquare modulo $p$, then $M^p-M$ is invertible and formal uniqueness gives at most one determination there. This proves $\delta\le1$.

If the third candidate is a constant root then a nonzero horizontal scalar $F$ exists in the main function field: the determinant is zero already over its $p$th powers, as can be tested by the injective embedding at the marked point. At a tame point with $U_*=-6$ on reduction, use $Z=\operatorname{ord}_y F/e\bmod p$. In $u^3\mathcal L_{-1/6}$ the leading coefficient condition is
$$
 Z(Z-1)(Z-2)-3Z(Z-1)-9Z+4=0 .
$$
Thus a rootless cubic excludes these points. We place no corresponding stationarity condition at wild points.

## 5. The obstruction at a nonzero finite pole

Use $r=-1/6$, $t^p=b^p$ and the divided series of §3. With $A=U/t^2$ the operator, multiplied by $t^3u_c^3$, is
$$
 \theta(\theta-1)(\theta-2)+B\theta(\theta-1)+C\theta+4rtU,\quad
 B=\theta U/U-2,\quad C=2zt^2-B^2 .
$$
Now $\theta=t\partial_t$. Divide row 0 by $b^p$ (the constant input contributes zero by the centre condition), then set $b^p=0$. The diagonal of the unwrapped operator is $j^2(j-5)$. With trial constant 1 solve rows 1 through 4. The residual in row 5 is
$$
 (9137-2250z)/2160 .
$$
If this is nonzero, a nontrivial kernel modulo the maximal ideal must instead start at degree 5. Such a kernel is necessary for exact singularity by clearing denominators and making a vector primitive. Normalize its coefficient at degree 5 to 1. Solve rows $6,\ldots,p-1$. The row at degree $p$, namely the divided row zero, has residual $C_\alpha(E)$. This is polynomial of degree at most $\lfloor(p-5)/6\rfloor=f-1$ by $\deg_E a_j\le\lfloor j/6\rfloor$ and the same induction starting five degrees later for this vector. Only the ordinary unwrapped coefficients through $p-5$ enter.

Therefore for this candidate, $m_i$ is bounded by the sum of multiplicities **in $H_\alpha$** of roots shared with $C_\alpha$, taking the full $f$ if the row 5 obstruction vanishes. A gcd degree alone would not in general bound that sum. In the computation [finite.py](finite.py) with [finite.cpp](finite.cpp), norms down to the prime field have coprime $H,C$ in all 82 geometric cases for the 41 primes $13\le p\le457,\ p\equiv1\bmod6$. Coprimality of norms is sufficient. A repeated factor of the norm of $H$ at 79 is harmless. These are finite checks.

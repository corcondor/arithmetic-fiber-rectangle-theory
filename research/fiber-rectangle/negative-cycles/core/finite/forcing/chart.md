# The two residual equations

Yuta Shibahara (corcondor) and AI. Unrefereed, 2 January 2027. Continue [the normalization](normalize.md), with $p\ge13$, $k=\overline{\mathbb F}_p$ and $f=\lfloor p/6\rfloor$. We work in a completed algebraic closure at a finite time. We count with centers only after fixing them intrinsically.

## 1. Center and grading

After the cusp reduction of (3) in the normalization, set

$$
b=\lambda C,\qquad \tau_c=\frac{\tau}{1+b},\qquad
u_c=u(1+b)^{-5/7},\qquad z=u_c^2,\qquad
t=b+\epsilon/\tau_c=bT,\quad T^p=1,
$$

$$
U=t^2\tau_c^2\widehat X=\sum_{j=0}^{p-1}U_jT^j .
$$

Choose $C$ reducing to $c_0$ so that $U_{p-1}=0$. Before that choice the reduction is $T^2/(T-1+c_0/\bar C)^2$. At $\bar C=c_0$ the derivative of the indicated coefficient is $2/c_0$. Hensel gives a unique choice and $\bar U=1$. Conversely in a centered solution, the values of $X,\dot X$ give

$$
b\sim-2X/(\tau\dot X).
$$

Thus any two possible centers have ratio reducing to one, so uniqueness applies independently of $\lambda$. Here and below $\sim$ means their quotient tends to 1.

With $\theta=T\partial_T$, the folded equation is

$$
\mathcal F=(\theta-2)(\theta-3)U-6U^2-b^4 T^4G(bT)=0.
\tag{4}
$$

Prescribe $Y=U_6$ and solve every row except $6,p-1$ near $U=1$. The diagonal entries $(j-6)(j+1)$ are units there. The result lies in $k[z][[b,Y]]$ by recursion. In row $j$ each monomial $b^aY^d$ satisfies

$$
a+6d\equiv j\pmod p .
\tag{5}
$$

This follows by addition of the row numbers modulo $p$ under multiplication and holds also for the residuals. Moreover positive exponents of $b$ start at 4.

Write $A_*=[T^{p-1}]\mathcal F$. Provided $A_*=0$ and $b\ne0$, the remaining row vanishes exactly when

$$
B_*=[T^1]G'(bT)U=0 .
\tag{6}
$$

Indeed put $Z=U/T^2$ and differentiate $Z'^2-4Z^3-2b^4G(bT)Z$ in $T$. Its coefficient at $T^{p-1}$ vanishes. On the right this gives $2[T^6]\mathcal F$ times $[T^{p-1}]T^2 Z'=-2U_0$, minus $2b^5B_*$. All coefficients refer to the representative of degree below $p$. Formula (6) has the congruence (5) with $j=1$.

## 2. The autonomous face

If $p=6f+1$, $[Y^f]A_*(0,Y)\ne0$. If $p=6f+5$, writing $e=f+1$, we have

$$
A_*(0,Y)=0,\qquad U_1(0,Y)=c_1Y^e+O(Y^{e+1}),\quad c_1\ne0,\qquad
[b^4Y^f]A_*=c_2G_0,\quad c_2\ne0.
\tag{7}
$$

First prove the autonomous family for $p=6f+5$. On $y^2=4x^3+h$ set $x=s^{-2}$ and $y=-2s^{-3}(1+hs^6/4)^{1/2}$. The parameter with $dT=dx/y$ can be taken to be

$$
T=(1+hs^6/4)^{-p/2}
\sum_{j=0}^{(p-1)/2}\binom{(p-1)/2}{j}\frac{(h/4)^j s^{6j+1}}{6j+1}.
$$

The first factor denotes the inverse $p$th power of the square root and has derivative zero. The denominators are units since the first positive multiple of $p$ congruent to $1\bmod6$ is $5p$. Revert this series to get $x(T)=T^{-2}-hT^4/28+\cdots$ with terms of form $h^d T^{6d-2}$, solving $x''=6x^2$ and $x'^2=4x^3+h$. At each $h$ degree we can evaluate at $T^p=1$. Translate $T$ to $T+c(h)$ inside $x$ **before** evaluation. Impose $[T^{p-1}]T^2 x(T+c)=0$, possible since the derivative in $c$ at zero parameters is $-2$. Its $Y$ coefficient parameter is $-h/28+O(h^2)$, invertible in $h$. Therefore the autonomous family solves both residual equations for every formal $Y$ at $b=0$ (here the residuals mean rows $6,p-1$ of (4)). For $Z=x(T+c)$ its coefficient $[T^{p-1}]Z=[(T-1)^{p-1}]Z$ is $U_1$. It is the coefficient $J=\binom{3f+2}{2f+1}4^{2f+1}h^{f+1}$ by [the cubic calculation](normalize.md). This gives the assertion about $c_1$.

It remains to check the leading obstruction in both congruence classes. In weight $p-1$ nothing wraps. Use a formal variable $t$ in place of $bT$ and a free parameter $E$ at row six. For $p=6f+1$ omit the forcing and for $p=6f+5$ use only a constant forcing $d$ with $d^2=0$, so its contribution to row four is $d$. The only possible obstruction at weight $p-1$ is a multiple of $E^f$ in the first case and of $dE^f$ in the second. If that multiple were zero the ordinary Laurent construction would give

$$
X=t^{-2}-(d/10)t^2+Et^4+\cdots,\qquad X''=6X^2+d+O(t^{p-4}).
$$

The differentiated energy gives $X'^2=4X^3+2dX-28E+O(t^{p-6})$, as no nonzero multiple of $p$ occurs between exponents $-6$ and $p-7$. In

$$
(4X^3+2dX-28E)^{(p-1)/2}X'
$$

the coefficient at $t^{-2p-1}$ is $-2H$ by exact differentiation of all the other powers. Here $H$ is a nonzero multiple of $E^f$ or $dE^f$, by the binomial coefficients in the normalization. But the same expression is $X'^p+O(t^{-2p})$, a contradiction. The $d$ test extracts precisely the term linear in $G_0$ at $b^4$. This proves (7).

## 3. Ordinary scaling including the double time

Now take $\nu Y\ge6\nu b$ and put $E=Y/b^6$. This is compulsory for $p=6f+1$: otherwise the $Y^f$ term in row $p-1$ would have uniquely smallest valuation by (5). Divide the two residual rows by $b^6$ and $b^{p-1}$ respectively. We now have two equations with powers of $b^p$ and coefficients polynomial in $E,z$. At $b=0$ they are

$$
-G_2=0,\qquad H_z(E)=0.
\tag{8}
$$

Here $H_z$ denotes the residual from the unwrapped recurrence, independent of the Hasse notation above. Set $a_0=1$, $a_6=E$, $a_{p-1}=0$. For $1\le i< p-1$, $i\ne6$, use

$$
(i-6)(i+1)a_i=6\sum_{l=1}^{i-1}a_l a_{i-l}+G_{i-4}
$$

with negative subscripts zero. $H_z(E)$ is minus the right side at $i=p-1$. Thus $\deg H_z=f$ by §2 except when $p\equiv5\bmod6$ and $P=Q=0$. In that class the only common time is at $p=227$, $z=186$, since

$$
\operatorname{Res}(P,Q)=2\cdot3^3 5^8\cdot11^2\cdot37\cdot227 .
$$

There $\deg H_z=36=f-1$ by [the short difference test](collision.py), which gives $\Delta^{36}H_z(0)=187$ and $\Delta^{37}H_z(0)=0$. The degree before testing is at most 37. In characteristic 37 the autonomous obstruction already has degree $f$ regardless of $Q$.

Both roots of $P$ are nonzero. Let $\alpha^2$ be such a root with multiplicity $l$ and fix a sign of $\alpha$. There is a contribution of **exactly** $l\deg H_{\alpha^2}$ ordinary sheets above $\alpha$ over all horizontal components. Sheets count the sum of ramification indices. Here are the details, since a degree bound alone would not justify the later improvement in the discrepancy cutoff.

Use $u-\alpha$ as base variable, $u_c-\alpha$ and $E-E_0$ as fiber variables near any zero $E_0$ of (8). Substitute $b=(u/u_c)^{7/5}-1$ with root one at the closed point. In the special fiber $b$ is a parameter in $u_c-\alpha$. The first equation is a unit times $(u_c-\alpha)^l$ there since the correction is divisible by $b^p$ and $l\le2$. The second reduces modulo $u_c-\alpha$ to $H_{\alpha^2}(E)$. Thus the special-fiber equations form a regular sequence of colength $l\,\mathrm{mult}_{E_0} H_{\alpha^2}$ by successive division. The completed quotient is a finite free module of that rank over $k[[u-\alpha]]$: lift a basis of the special fiber by successive approximation (the base and maximal ideal topologies agree since the special fiber has finite length). Regularity of the sequence of the two equations and base parameter, in any order in the regular local ring, gives torsion-freeness. Equivalently the first syzygy of the two equations modulo the base parameter is generated by their Koszul relation, which lifts, so any factor of the base parameter cancels in the quotient.

In the generic fiber $b$ cannot vanish, since (8) would force $u^2$ constant. Each solution gives a Taylor trajectory, and conversely the center construction and the implicit nonresonant rows are unique, including over dual numbers. Thus the [generic simplicity lemma](normalize.md) makes this count a count of distinct determinations after algebraic closure. We have $u_c-\alpha=O(b^{p/l})$ in valuation notation. In particular all ordinary poles here lie over nonzero time, and the expansion of $\rho$ differs by an integral function from

$$
\frac{-3}{\alpha(u-\alpha)^2}+\frac{9}{5\alpha^2(u-\alpha)} .
\tag{9}
$$

Indeed $U(1)=1+O(b^4)$ and one can replace $\tau_c$ by $\tau(\alpha)$ to this accuracy in the singular part $-3u^{-1/5}U(1)/(\tau-\tau_c)^2$. Apply the chain rule as in [transformation.py](transformation.py). The possible double root at 2689 is included.

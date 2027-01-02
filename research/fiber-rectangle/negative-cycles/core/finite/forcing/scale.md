# The extra poles for primes congruent to five modulo six

Yuta Shibahara (corcondor) and AI. Unrefereed, 2 January 2027. We use (2) of [the normalization](normalize.md) and (4)–(9) of [the centered calculation](chart.md). Put $p=6f+5\ge17$, $e=f+1$, so $6e=p+1$.

## 1. A second scale

Suppose $0< \nu Y<6\nu b$. In row $p-1$ there is no autonomous term, by (7). The least possible valuation is that of $b^4Y^f$: terms with $d< f$ require $a\ge4+6(f-d)$, terms with $d>f$ require $a\ge4$. Thus (7) forces $G_0=0$ in the residue field. In particular we are at a nonzero root $\alpha^2$ of $Q$ and $G_1$ is a unit. By (6) and (7), $Y^e/b$ is integral: otherwise the autonomous leading term $c_1G_1Y^e$ in (6) has strictly smallest valuation.

Put

$$
x=b^6/Y,\qquad W=Y^e/b,\qquad x^e W=b^p,\qquad xW^6=Y^p .
$$

Here $x$ is small. These symbols are local, distinct from the original bracket variables. We claim that

$$
A_*/(b^4Y^f)=\mathcal A(x,W,z),\qquad B_*/b=\mathcal B(x,W,z)
$$

are series in $x$ with coefficients polynomial in $W,z$. Indeed a monomial with $a+6d=p-1+\ell p$ in the first row becomes $W^\ell x^{(a-4+\ell)/6}$. We have $\ell\ge0$ and $a\ge4$. In the second row $a+6d=1+\ell p$, giving $W^\ell x^{(a-1+\ell)/6}$, where $a=0$ implies $\ell\ge1$. For a fixed power of $x$ only finitely many terms occur. Consequently

$$
\mathcal A(0,W,z)=c_2G_0,\qquad
\mathcal B(0,W,z)=2G_2+c_1G_1W.
\tag{10}
$$

The mixed derivatives are not needed: the system is triangular at zero with invertible diagonal for the variables $z,W$. There is a unique pair of series $z(x),W(x)$ for each root of $Q$. The constant $W(0)$ is nonzero except at the common root for $p=227$.

At that root $z=186$, $G_1=127$ and $G_2=0$. The coefficient $[x]\mathcal A(x,0,z)$ is the unwrapped term with $a=10,d=f-1$. It is $[E^{36}]H_z=187/36!\ne0$ by (8) and [collision.txt](collision.txt). Thus $z'(0)\ne0$. In $\mathcal B(x,0,z)$ the coefficient of $x$ with $z$ held fixed is zero, since $a=7$ is incompatible with $a+6d=1$. Since $G_2$ has a simple zero at 186, $W'(0)\ne0$. This proves that the exceptional zero has exact order one.

## 2. One point above each time

Let $l=\operatorname{ord}_x W(x)\in\{0,1\}$. In the perfect coefficient field take

$$
x=\xi^p,\quad w(\xi)^p=W(\xi^p),\quad
b=\xi^e w(\xi),\quad Y=\xi w(\xi)^6,\quad u_c^2=z(\xi^p).
$$

Use the sign $u_c(0)=\alpha$ and set $u=u_c(1+b)^{5/7}$. The two residuals vanish by construction. Equation (6) and $A_*=0$ imply all rows of (4), producing a genuine horizontal solution over $k((\xi))$. Conversely any pole of the second scale gives these series by uniqueness of (10) and of $p$th roots. Write

$$
E'=e+l,\quad d'=1+6l,\qquad 6E'-d'=p.
$$

Then $\operatorname{ord}_\xi b=E'$, $\operatorname{ord}_\xi Y=d'$ and $u_c-\alpha=O(\xi^p)$. The time map has order $E'$ prime to $p$, hence is tame. No sheets are identified. Indeed $b,Y$ belong to the completed solution field by uniqueness of centering. For the latter assertion one can start with $\lambda=-2X/(\tau\dot X)$ in that field and apply Hensel there. Thus $x=\xi^p$ also belongs to it. The subfield of $k((\xi))$ containing $k((\xi^p))$ and $b$ must be all of $k((\xi))$ since $p\nmid E'$. Equivalently its value group contains both $p$ and $E'$. The series determine just one normalized point with $E'$ embeddings. At the merged time $(E',d')=(39,7)$; otherwise the pair is $(e,1)$.

This completes the pole classification at finite places. If $u$ tends to zero both $u^3\rho$ and $u^4 v$ are integral, since neither $P$ nor $Q$ vanishes at zero. At nonzero times every ordinary or extra pole has orders $-2E',-3E'$ for $\rho,v$ respectively, with $E'$ replaced by the sheet index in the ordinary case. The leading velocity follows directly by differentiating the Taylor trajectory, even in a wildly ramified parameter.

## 3. Which fractional terms contribute to the residue?

Use $\alpha$ as above, $\delta=u-\alpha$ and $z_0=\alpha^2$. For the extra point,

$$
\rho=-3u^{-1/5}\frac{U(1)}{(\tau-\tau_c)^2}+B .
$$

Only terms through valuation $E'$ in the numerator can affect the residue after multiplication by an analytic function and $du$. The shift in $\tau_c$ has order at least $p>2E'$, so it is harmless. The following identity controls possible contributions from all lower fractional powers:

$$
\frac{Y^{E'}}{b^{d'}}=\frac{W(x)}{x^l}.
$$

The right hand side is a unit constant modulo $\xi^p$. Thus with a choice of the $E'$th root of $b$, $Y$ is a constant times $b^{d'/E'}(1+O(\xi^p))$. Moreover $b$ differs from $\tau/\tau(\alpha)-1$ by $O(\xi^p)$ and $db/d\xi$ has order $E'-1$. The parameter $b^{1/E'}$ is uniformizing. All coefficients from the base have only integer powers of $b$ to the relevant order. In $U(1)$, modulo terms of order greater than $E'$, only pure powers of $Y$ occur, since $b$ starts in degree 4. Every term of fractional degree strictly between 0 and 1 therefore contributes zero to the residue.

In the ordinary $Q$ case the unique linear term from these powers is $[Y^e]U_1(0,Y)\cdot Y^e=c_1 W(0)b$, by (5). In the merged case there is no such term since $7\nmid39$. In both cases the coefficient is $-2G_2/G_1$ by (10). Hence the simple polar coefficient in the integer part of $\rho$, multiplied by $\alpha^2$, is

$$
\frac95+\frac{42}{5}\frac{G_2}{G_1}
=\frac95+3\alpha^{7/5}\frac{\ddot g}{\dot g}
=-30+\frac{6 z_0}{z_0-1} .
$$

The last equality is reduction modulo $Q$ as in [transformation.py](transformation.py). The division is legitimate since $Q(1)=266$ and $p\equiv5\bmod6$. At a merged time the value is $9/5$.

In particular the combined residue at the two extra points for $\pm\alpha$ of $u^{2j}\rho\,du$ on a component containing both is

$$
2\left(\frac{z_0}{z_0-1}-5-j\right)z_0^{j-1}
+ l\,(18/5-12j)z_0^{j-1}.
\tag{11}
$$

Indeed a base simple pole acquires the factor $E'=1/6+l$ in the residue field. The last summand supplies the one ordinary sheet lost at each merged time. There is no separate ordinary point for that sheet.

# The deformation is an isometry in selected discrepancy coordinates

Yuta Shibahara's single-bracket project. Proof developed by ChatGPT, unrefereed.

## 1. The two roots in one formula

Use [the original two-variable interpolation, equation (3)](../kernel/roots/README.md). Denote its series by $U^*_{m,t}$, put $M_i(m,t)=f(m)[x^i]U^*_{m,t}$ and
$$
 D_a(m,t)=M_{7^{a+1}}(m,t)-M_{7^a}(m,t),\qquad f(m)=2m^2(m+1).
$$
Write $v=\nu_7$, $v(0)=+\infty$. For **every** positive integer $m$ in the following classes and **all** $t_1,t_2\in 1+7\mathbb Z_7$,
$$
 \boxed{v(D_a(m,t_1)-D_a(m,t_2))=v(f(m))+v(t_1-t_2)}
 \tag{1}
$$
holds for the indicated $a$:
$$
 \begin{array}{c|ccc}
 m\bmod7 &0&-1&1\\ \hline
 a & a\ge1 & a=1 & a\ge2 .
 \end{array}
$$

For $r=13,29$, $m=r+49k$, $k\ge0$, take $a=1$ for $13$, any $a\ge2$ for $29$. The unique root $\tau_m$ of $L_m(t)$ in this disk then satisfies
$$
 \boxed{v(D_a(m,\tau_m)-D_a(m,1))=2+v(k-\kappa_r).}\tag{2}
$$
Indeed $v(\tau_m-1)=e_r+v(k-\kappa_r)$ with $e_{13}=1,e_{29}=2$ and $v(f(m))=2-e_r$. Thus on the two candidate classes the same distance, with the same additive constant, appears in two different consecutive coefficient differences. The equality allows both sides to be infinite.

## 2. Reduction of the tangents to rational functions

Use $U_r$ of [the winding cubic](cubic.md), with parameters $r,t$. Then $U^*_{m,t}(x)=U_m(tx)$, since $K_t(x)=K(tx)/t$ and the Euler operator commutes with rescaling. After applying $\mathcal C$ at $p=7$, the contribution to the derivative at $t=1$ from the argument $tx$ is zero modulo 7. All derivatives below are first derivatives at $t=1$ in characteristic seven.

Set
$$
 q=z^2-2z-2,\quad \chi=\frac{-2z(z-3)^5(z+1)}{3(z-1)^3(z+2)^4},
 \quad w=\frac{z(z-3)^2q}{(z-1)^2(z+2)^3},\quad J=z\chi'/\chi .
$$
By [the first-digit proof](../kernel/layers/README.md), $W(\chi)=w$. Pull back coefficients of logarithmic differentials by $h\mapsto h^\#=J h(\chi)$. Then $(\mathcal C_x h)^\#=\mathcal C_z h^\#$. Indeed on a monomial $x^n$ with $7\nmid n$ its pullback is a scalar multiple of $z\,d(\chi^n)/dz$, killed by $\mathcal C_z$. For $7\mid n$ use $\mathcal C_z(F^7 J)=F\mathcal C_z J$ and $\mathcal C_z J=J$ by the split factors of $\chi$. The same proof applies to Laurent series. This pullback preserves order at zero and multiplies leading coefficients of order one by $\chi'(0)=3$.

Let $N$ be the operator in (1) of the winding cubic, with twist variable renamed $b$, so $E_b=E+b$. Work on the field $\mathbb F_7(z)$ over $\mathbb F_7(z^7)$ using $E=(\chi/\chi')d/dz$. This computes the same determinant after the pullback, since the powers $1,\chi,\ldots,\chi^6$ remain independent over seventh powers by their orders at zero. Rename the constant-field variable $z^7$ back to $z$ **after** taking the determinant. At $(r,t,b)=(1,1,0)$ the determinant vanishes and its partial derivatives are
$$
\begin{aligned}
 Z&=\partial_b\det N=2(z+2)q/(z-3)^3,\\
 R&=\partial_r\det N=-3(z+2)^2/(z-3)^2,\\
 T&=\partial_t\det N=3z(z+3)(z^2-z-3)/((z-3)^2q).
\end{aligned}\tag{3}
$$
Because the derivative of $b^7-b$ is $-1$, the implicit derivatives of the root $y$ at that point are $R/Z,T/Z$ in the two parameters. Equation (2) of the winding cubic therefore gives
$$
 (\mathcal C\partial_t(f U_1))^\#=JT/Z,\qquad
 (\mathcal C\partial_r(f U_r)|_{r=1})^\#=J(1+R/Z).
$$
Here $f=f(r)$ is evaluated inside the derivatives. The second expression is fixed by $\mathcal C_z$.

At $\alpha=0,-1$, formula (3) of the winding cubic determines $\mathcal C U_\alpha$ for $t=1$. For the derivatives one can also directly solve the linear equation
$$
 L_\alpha U_\alpha=K,\qquad L_\alpha\partial_t U_\alpha=-U_\alpha,\qquad
 L_\alpha=1+2K(E^2-(3\alpha+1)E+3\alpha^2+2\alpha).
$$
These follow from the equation after multiplication by $t$. Use $K=w^3/\chi^2$ after pullback.

## 3. The full sequence of derivative differences

At $\alpha=0,-1$ put $H_\alpha=\partial_t U_\alpha$. At $\alpha=1$ put $H_1=\partial_t(f(1)U_1)$. Define $B_{\alpha,a}=(\mathcal C^a(\mathcal C-1)H_\alpha)^\#$ for $a\ge1$. The identities are
$$
 \begin{aligned}
 B_{0,1}&=\frac{-3z(z-2)(z-1)(z+2)}{(z-3)^2(z+1)^2q},\\
 B_{-1,1}&=\frac{z(z+1)}{3(z-1)^3},\qquad
 B_{1,1}=\frac{-2z^3}{3(z+2)^2q},\\
 (B_{0,a},B_{-1,a},B_{1,a})&=(-1)^{a-2}(-3,0,1)z/q\quad(a\ge2).
 \end{aligned}\tag{4}
$$
The [exact rational certificate](jets.py) verifies (3) and the first two steps of (4), as well as $\mathcal C_z(z/q)=-z/q$, proving the last line by induction. For (3) it clears a common denominator on the seven basis vectors $1,z,\ldots,z^6$ and differentiates the determinant by replacing one column at a time. The two structural systems use the same basis. Rational Cartier selection uses $\mathcal C(A/B)=\mathcal C(AB^6)/B$ with polynomial inputs. [Output](jets.txt).

The order-one coefficients in (4) are nonzero exactly in the cases selected in (1). Thus the derivative of $D_a/f(m)$ at 1 is a unit in those cases. This is an integral polynomial in $t$ before differentiation, by triangularity of the equation for $U^*$. Its divided difference over any two points of $1+7\mathbb Z_7$ reduces to the same derivative. This proves (1).

The persistence at $\alpha=0,1$ comes from the nonsplit quadratic $q$. It gives the following additional distinction for the $29$ class. By [the convergence argument](limit.md), $D_a(m,1)$ tends to zero while $v(D_a(m,t))$ stabilizes at $v(t-1)$ for each fixed $t\ne1$ in that disk. Consequently in the extended valuation sense
$$
 \lim_{a\to\infty} v(D_a(m,\tau_m))=2+v(k-\kappa_{29}).
$$
This criterion still requires a proof of nonconvergence to zero at the special algebraic point $\tau_m$ to exclude an integer root.

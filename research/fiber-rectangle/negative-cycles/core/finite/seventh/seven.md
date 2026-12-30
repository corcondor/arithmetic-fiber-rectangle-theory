# At seven the full sequence converges

Use the [ordinary path normalization](../sixth/ternary.md) $S_n=L_n/(4^{n-1}(n-1)!)$ for the original repeated bracket. Put $n=k7^a$ with $k\ge1$ fixed.

**Theorem.** The limit of $S_{k7^a}$ exists in $\mathbb Z_7$ for every $k$. The limits are linear combinations of five functions of $k$ with coefficients independent of $k$. In particular,

$$
 (S_{7^a},S_{2\cdot7^a},\ldots,S_{6\cdot7^a})
 \equiv (0,2,4,3,2,6)\pmod7,\qquad a\ge2 .
$$

Thus for $2\le k\le6$ and $a\ge2$, $v_7(L_n)=v_7((n-1)!)$. The statement at $k=1$ only asserts divisibility and convergence.

## 1. Parametrizing the system

Keep $W,C$ from [the all-prime argument](cartier.md), and write $x=X(z)$, a series of order one with unit leading coefficient to be chosen. Set

$$
 w=W(X),\quad h=w/X',\quad D=h\,d/dz,\quad V=Dw,\quad A=w C(X).
$$

Then

$$
 DX=w,\quad Dw=V,\quad DV=g(X,w,V)=\frac12+\frac{w(V-1)}{2X},
 \qquad (1-V)A+2X D^2 A=X D^2V .
 \tag{1}
$$

Indeed $D$ represents $W\partial_x$. The last identity follows by differentiating $w^2D(A/w)=wDA-VA$ and using $1-2DV=w(1-V)/X$.

Over $\mathbb F_7$ the following solution was found by series interpolation. Verification by substitution proves the identities in every degree. Write $q=z^2-2z-2$ and $r=z^3-z^2-z-3$. The subscript 0 denotes rational functions also used as fixed lifts over $\mathbb Z_7$:

$$
\begin{aligned}
 X_0&=\frac{-2z(z-3)^5(z+1)}{3(z-1)^3(z+2)^4},&
 w_0&=\frac{z(z-3)^2 q}{(z-1)^2(z+2)^3},\\
 V_0&=\frac{-z r}{3(z-3)(z-1)(z+2)^2},&
 h_0&=\frac{-z(z-1)^2(z+2)^2}{(z-3)^2(z-2)},\\
 A_0&=\frac{2z^2(z^4+z^3-2z^2-z-1)}{3(z-3)^5(z+2)^3}.
\end{aligned}
$$

All identities (1) hold modulo 7 and $X_0,w_0$ both start with $3z$ there. Inverting $X_0$ and using triangular uniqueness gives the original branch of $W,C$.

## 2. Why the extra quadratic factor does not introduce a pole

Let $R$ be the localization of $\mathbb F_7[z]$ obtained by inverting $z$ and $z-\beta$ for $\beta\in B=\{1,-1,2,-2,3\}$. We show that at every precision there is a parametrization with poles only at these points and infinity. At zero the actual series are regular. In particular a denominator $q$ must be excluded even though it occurs in $w_0$ as a zero.

Since $q,r$ are coprime there are $\alpha,\beta_*$ in $R$, regular at zero, with $\alpha w_0+\beta_* V_0=z$ in characteristic seven. This follows by the polynomial Bézout identity after removing $z$ and the displayed linear factors. Lift $\alpha,\beta_*$ with the same allowed poles and impose

$$
 \alpha (X-X_0)+\beta_* (W(X)-w_0)=0.
 \tag{2}
$$

At zero $\alpha(0)+\beta_*(0)=1/3$ modulo 7, as $V_0$ also starts with $3z$. Recursion gives a unique $X\in z\mathbb Z_7[[z]]$, reducing to $X_0$. Now all five series are defined over $\mathbb Z_7$ by the original $W,C$.

Suppose lower digits are represented with these poles. At the next digit the variations $u=(u_X,u_w,u_V)$ and $\lambda=\delta h/h_0$ of the first three equations solve, in characteristic seven,

$$
 D u-J u+\lambda f=e,\qquad \alpha u_X+\beta_* u_w=e_0,
 \qquad f=(w,V,g),\qquad J=\frac{\partial f}{\partial(X,w,V)} .
 \tag{3}
$$

Here and in the linear algebra below coefficients are evaluated on the reduced solution, $D=h_0\,d/dz$, and $e,e_0$ are known over $R$. Division of residuals by powers of seven is legitimate after clearing the allowed denominators. Inverses of $X,h$ at lower digits use geometric expansion since $X_0,h_0$ are units of $R$.

The identity $Df=Jf$ shows $D-J$ preserves $Rf$. This is a direct summand of $R^3$, since $(\alpha,\beta_*,0)f=z$ is a unit. On the quotient $R^3/Rf$ we have a linear map over

$$
 R_0=\mathbb F_7[y,1/y,1/(y-\beta):\beta\in B],\qquad y=z^7.
$$

The ring $R$ is free of rank seven over $R_0$ with basis $1,z,\ldots,z^6$. The quotient is free of rank 14 over $R_0$, since it is a direct summand over this principal ideal domain.

To compute the determinant we may work over the fraction field. On the quotient use coordinates $U=w u_w-Vu_X$ and $T=w u_V-gu_X$. They give a basis of coordinates there since $w\ne0$. Over the fraction field of $R_0$ this change of coordinates conjugates the endomorphism and preserves its determinant, even though the change itself need not be invertible over $R_0$. Direct differentiation gives the induced map

$$
 (U,T)\longmapsto\left(DU-T,\ 
 DT-\left(\frac Vw+\frac w{2X}\right)T+\frac{U}{2w}\right).
$$

For the second coordinate use $g_w-g/w=-1/(2w)$. Eliminating $T$ shows that the determinant equals, up to sign, the determinant of the scalar operator
$$
 \mathcal D=2wD^2-(2V+w^2/X)D+1
$$
divided by the determinant of multiplication by $2w$. This last determinant is $(2w)^7$ as a function of $y$ because $z^7=y$ in characteristic seven. The same norm rule holds for any multiplication operator here.

The two determinant identities needed over $\mathbb F_7[y]$ are
$$
\begin{aligned}
 \det\big((z-3)^3(z-2)^3(z+1)\mathcal D\big)
 &=-3(y-3)(y-2)^4(y^2-2y-2),\\
 \det\big((z-3)(z-2)^3(z-1)(z+2)^2\mathcal K\big)
 &=-4(y-3)^2(y-2)^3(y+1)(y+2),\\
 \mathcal K&=2X D^2+1-V .
\end{aligned}
$$
Each matrix is obtained by applying the displayed operator to $1,z,\ldots,z^6$ and replacing $z^{7i+j}$ by $y^iz^j$ for $0\le j<7$. The multipliers clearing the denominators are units in $R$. In the first identity the only nonunit factor of the determinant over $R_0$ is precisely $q^7=y^2-2y-2$, canceled by the determinant of multiplication by $2w$. Thus the quotient map is invertible over $R_0$.

This determines the class of $u$ in $R^3/Rf$. Adding a multiple of $f$ determines the unique representative satisfying the second equation of (3). The first equation now recovers $\lambda$ in $R$. The second determinant gives the digit of $A$ over $R$ as well. All inverse calculations also hold over the Laurent series field at zero, using the same basis over $\mathbb F_7((z^7))$. The actual digits are regular at zero and unique there, so apparent poles at zero can be removed. Lifting rational representatives regular at zero with the correct constant terms continues the induction.

## 3. Residue extraction with split poles

Put $\theta=z C(X)X'/X=zA/(Xh)$. It has zero constant term. The preceding proof gives a rational representative of $\theta$ modulo $7^m$ with finite poles confined to $B$. Here $X_0,h_0$ have only allowed zeros and poles. Change variable in the formal coefficient residue to obtain
$$
 [x^n]C=\operatorname{CT}_z\,\theta X^{-n}.
$$
At $n=k7^a$ and $a\ge m-1$ we may replace $X$ by $X_0$, since $X/X_0\equiv1\bmod7$. Furthermore
$$
 X_0(z)^{-k7^a}\equiv
 X_0(z^{7^{a-m+1}})^{-k7^{m-1}}\pmod{7^m}.
$$
This follows by starting with the seventh-power congruence modulo seven for the Laurent series $X_0^{-1}$, then raising both sides to $7^{m-1}$.

Let $T$ select every seventh coefficient, starting at index zero. The last constant term modulo $7^m$ now uses $T^{a-m+1}\theta$ against $X_0(z)^{-k7^{m-1}}$. For each $\beta\in B$ let $\widehat\beta$ be the unique unit congruent to $\beta$ with $\widehat\beta^7=\widehat\beta$. Existence and uniqueness follow by lifting one digit at a time, since the derivative of $t^7-t$ is a unit. At a fixed precision the poles of the rational representative can be moved from $\beta$ to $\widehat\beta$ by a finite geometric expansion. The differences between distinct lifts are units. Partial fractions thus give a polynomial and a finite sum of multiples of $(1-z/\widehat\beta)^{-j}$ with $j\ge1$.

For $l\ge1$ the coefficient at index $7^s l$ of the last expression is
$$
 \widehat\beta^{-l}\binom{7^s l+j-1}{j-1}
 \equiv\widehat\beta^{-l}\pmod{7^m}
$$
once $s\ge m+\lfloor\log_7(j-1)\rfloor$ for $j\ge2$, by the product formula. For $j=1$ the identity is exact. The polynomial contributes no positive coefficient for large $s$. The constant coefficient is always zero in the sum for $\theta$. Hence $T^s\theta$ stabilizes modulo $7^m$ to
$$
 \psi(z)=\sum_{\beta\in B} c_\beta\,\frac{z}{\widehat\beta-z}.
$$
The $c_\beta$ are compatible across precisions since the first five positive coefficients form an invertible Vandermonde system. Each individual basis function is fixed by $T$. Consequently the limits
$$
 J_\beta(k)=\lim_{a\to\infty}\operatorname{CT}_z\,
 \frac{z}{\widehat\beta-z}X_0(z)^{-k7^a}
$$
exist by the same seventh-power congruence. This proves, using (2) in [the general theorem](cartier.md),
$$
 \lim_{a\to\infty} S_{k7^a}=\sum_{\beta\in B}c_\beta J_\beta(k).
$$

## 4. The first digit

Modulo seven one has
$$
 \theta=\frac{z(z-2)(z-1)(z^4+z^3-2z^2-z-1)}
 {(z-3)^8(z+1)(z+2)} .
$$
The order at each finite pole is at most eight, so $T^2\theta=\psi\bmod7$. The weights are the negatives of the residues of $\theta\,dz/z$ at the poles, since each $(1-z/\beta)^{-j}dz/z$ has residue $-1$ there. This yields $c_3=5$, $c_{-1}=6$, $c_{-2}=3$ and the other two zero modulo seven. Extracting $[z^k]\psi(z)(z/X_0)^k$ gives the asserted six residues.

[seven.py](seven.py) verifies the rational identities, the two polynomial determinants, the partial fractions and the six residues. It also evaluates the moving sums separately at $1\le a\le4$ for the same six values of $k$. See [seven.txt](seven.txt).

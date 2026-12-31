# A square-lattice period in the first fractional correction near a simple zero

Yuta Shibahara's question about constants in the error term. AI-assisted proof draft for the single-bracket project, unrefereed.

This calculation concerns the **local function** obtained after applying the operator product, evaluated near any accessible nonzero simple zero of the auxiliary trajectory. It identifies an elliptic period in the first fractional correction there. It does not determine the large-order asymptotics of the coefficient extracted at positive infinity.

## 1. Statement

Use the notation and coefficient bounds of [Local powers](Local_powers.md). Write $\rho''=2\rho(1-u\rho)$, $\rho(u_*)=0$, $u_*v_*\ne0$, $v_*=\rho'(u_*)$, $\tau=u-u_*$. Set $w=(4\rho)^{1/3}$, $T=\int_{u_*}^u w\,du$, $w_0=(4v_*)^{1/3}$, $t_0=3w_0/4$, and choose the coordinate

$$
 Y=(T/t_0)^{3/4}=\tau+O(\tau^3)
$$

with compatible branches. Define $M_n=27^n(3/4)_n^2(5/4)_n$ and $C_*=u_*w_0^2t_0^{7/4}/(4v_*)$. With $h=\partial_T\log w$, expand

$$
 A=T^2(-16h^2-5\partial_T h+2/w^2)=\frac14+\sum_{j\ge2}a_jY^j,
 \qquad
 U(Y)=\sum_{j\ge2}\frac{a_j Y^j}{9(3j/4-1)} .
$$

Let $K_4=\int_0^1(1-t^4)^{-1/2}\,dt$. Uniformly for $0<|Y|<r$ with $r>0$ sufficiently small, the monic bracket product $A_{n+1}=\prod_{j=1}^n(P-j)B$ satisfies

$$
 \boxed{\displaystyle
 \frac{T^{3n+7/4}w^2 A_{n+1}}{C_*M_n}
 =1+\frac{U(Y)-T^3/54}{n}
 -\frac{3\sqrt{\pi}}{160K_4}\frac{Y^2}{n^{3/2}}
 +O(n^{-2}).}
$$

For $P^nB$, omit $-T^3/54$ from the numerator of the $1/n$ term. In either case $U(Y)=-Y^2/10+O(Y^3)$. The apparent ambiguity in $T^3$ disappears since $T^3=t_0^3Y^4$.

## 2. Exact second Taylor coefficient

The differential equation gives

$$
 \begin{aligned}
 \rho&=v_*\tau(1+\tau^2/3+O(\tau^3)),\\
 w&=w_0\tau^{1/3}(1+\tau^2/9+O(\tau^3)),\\
 T&=t_0\tau^{4/3}(1+2\tau^2/45+O(\tau^3)),\\
 B&=\frac1{4\rho}\partial_u\left(-1-\frac{u\rho'}{\rho}\right)
 =\frac{u_*}{4v_*}\tau^{-3}(1-\tau^2+O(\tau^3)).
 \end{aligned}
$$

Hence $Th=1/4+3Y^2/20+O(Y^3)$, $T^2/w^2=9Y^2/16+O(Y^3)$. In addition to $A$, use $D_0=T^3(24h^3-2\partial_T^2h-2h\partial_T h-4h/w^2)=-1/2+\sum_{j\ge2}d_jY^j$. Substitution with $T\partial_T=(3Y/4)\partial_Y$ gives $a_2=-9/20$, $d_2=9/40$.

Write $X_n(Y)=T^{3n+7/4}w^2P^nB/(C_*M_n)=\sum x_{n,j}Y^j$. Then $x_{n,0}=1$, $x_{n,1}=0$, $x_{0,2}=-7/10$. By the recurrence in Local powers, with $\beta_{n,k}=-3n-7/4+3k/4$,

$$
\begin{gathered}
 x_{n+1,j}=r_{n,j}x_{n,j}-
 \sum_{\ell=2}^j\frac{a_\ell\beta_{n,j-\ell}+d_\ell}{\lambda_n}x_{n,j-\ell},
\\
 r_{n,j}=\left(1-\frac{j}{4n+3}\right)^2\left(1-\frac{j}{4n+5}\right),
\qquad
 \lambda_n=27(n+3/4)^2(n+5/4).
\end{gathered}
$$

At $j=2$ this reduces to

$$
 (4n+3)(4n+5)x_{n+1,2}=(4n+1)^2 x_{n,2}-4/5.
$$

The particular solution $-2/(5(4n+1))$ and the initial condition give the exact identity

$$
 x_{n,2}=-\frac{2}{5(4n+1)}
 -\frac{3}{10}\frac{(1/4)_n^2}{(3/4)_n(5/4)_n}
 =-\frac1{10n}
 -\frac{3\Gamma(3/4)}{40\Gamma(1/4)n^{3/2}}+O(n^{-2}).
$$

The last step uses Stirling's formula. This Taylor coefficient is identical for the monic product after normalization, since every lower power is multiplied by at least $T^3$.

## 3. Uniformity over higher coefficients

After the fixed linear rescaling from $Z=T^{3/4}$ to $Y$ and division by $C_*$, the bounds of Local powers give constants $C,H,R$ with $1\le R<H$ such that

$$
 |a_j|+|d_j|\le CR^j,\qquad
 |x_{n,j}|\le CH^j,\qquad
 |x_{n,j}|\le CH^j(j+1)^{6/5}/(n+1)\quad (j\ge2).
$$

For $j\ge3$, $n\ge k_0=\max(6,j)$, put $s=n+1$, $p_j=3j/4$, $u_j=a_j/(9(p_j-1))$. Expansion of the three factors gives

$$
 r_{n,j}=1-p_j/s+O((j+1)^2/s^2).
$$

The term $\ell=j$ with its minus sign contributes $a_j/(9s^2)+O(R^j/s^3)$. All other terms in the sum have total absolute value at most $CH^j(j+1)^{6/5}/s^3$ by $x_{n,1}=0$, $|\beta_{n,j-\ell}|\le Cs$ and summing $(R/H)^\ell$. Thus for $e_{n,j}=x_{n,j}-u_j/(n+1)$ we obtain

$$
 |e_{n+1,j}-r_{n,j}e_{n,j}|
 \le CH^j(j+1)^2/(n+1)^3 .
$$

Indeed $r_{n,j}u_j/s-u_j/(s+1)$ has leading term $-(p_j-1)u_j/s^2$, cancelling the displayed source. Here $0\le r_{n,j}\le e^{-9/(4n+5)}\le e^{-\alpha/(n+1)}$ with $\alpha=21/10>2$. Iterating from $k_0$ and using the integral test yields

$$
 |e_{n,j}|
 \le CH^j\left[\left(\frac{k_0+1}{n+1}\right)^\alpha+
 \frac{(j+1)^2}{(n+1)^\alpha}
 \sum_{k=k_0}^{n-1}\frac{(k+2)^\alpha}{(k+1)^3}\right]
 \le \frac{C'H^j(j+1)^\alpha}{(n+1)^2}.
$$

The same final bound for $n<k_0$ follows by the crude estimate. Summing for $|Y|\le 1/(2H)$ and replacing $1/(n+1)$ by $1/n$ proves the assertion for $P^nB$.

For the monic polynomial, the normalized contribution with one lower power is

$$
 -\frac{n(n+1)}{2\lambda_{n-1}}T^3 X_{n-1}(Y)=-\frac{T^3}{54n}+O(n^{-2}).
$$

All contributions with $k\ge2$ lower powers are bounded in sum by $C\sum_{k\ge2}((4e/9)^3 |T|^3/n)^k/k!$ by the factorial comparison in Local powers. This proves the uniform expansion.

## 4. The elliptic constant and its interpretation

By the beta integral $K_4=\sqrt\pi\,\Gamma(1/4)/(4\Gamma(3/4))$. The path from $-1$ to $1$ on one sheet of $y^2=1-t^4$, returning on the other, has integral $4K_4$ of $dt/y$. The birational change

$$
 X=(1+y)/t^2,\qquad V=\sqrt2 X/t
$$

gives $V^2=X^3+X$ and $dt/y=-dX/(\sqrt2 V)$. Its invariant is $j=1728$. This gives an exact square-lattice interpretation of the constant from the recurrence, independent of any proposed dominant branch. No assertion is made about algebraic independence of this period and multiple zeta values. The error estimate applies on the complex branch at $u_*$. It leaves the connection to $4^n[x^{n+1}]A_{n+1}$ at $u=+\infty$ open.

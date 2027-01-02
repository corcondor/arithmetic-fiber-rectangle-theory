# A distinguished root of the winding cubic in every valuation layer

Yuta Shibahara's single-bracket project. Proof developed by ChatGPT, unrefereed. The spectral parameter is an indeterminate throughout the extraction of the derivatives. This matters at the structural classes.

## 1. Determinant and root

Put $f(r)=2r^2(r+1)$, $E=x\partial_x$, $K=W^3/x^2$, $X=x^p$ as in [Part XIII](../thirteenth/curvature.md), $p\ge5$. Use the winding coefficients $A,B$ denoted by $\mathcal A,\mathcal B$ in [the preceding formula (3)](../zetabridge/frobenius.md), retaining $r$ as a variable. On the $p$-dimensional space over the field of series in $X$, put $E_z=E+z$, $Y=z^p-z$, $R=r^p-r$. Then

$$
\begin{aligned}
N &= K f(E_z)+t(E_z-r),\\
\det N&=2K(X)\left(Y^3+A Y+B-\frac{t^p R}{2K(X)}\right).
\end{aligned}\tag{1}
$$

Indeed the proof by cyclic traces through $t$-degree $p-1$ works with indeterminate $r$. The last degree is $\det(E_z-r)=Y-R$. Here $A=t^p/(2K(X))+\widetilde A$, with $\widetilde A,B$ regular in $X$.

Define $U_r=K G/t$ by

$$
G=1+\phi_r(E+f(r)U_r)U_r,\qquad
\phi_r(v)=(f(r-v)-f(r))/v.
$$

All coefficients are polynomials in $r,t^{-1}$. Use $\mathcal C\sum h_i x^i=\sum h_{pi}X^i$, identifying $X$ with $x$ for iteration. The distinguished root of the cubic (1) is

$$
\boxed{y=R+f(r)\mathcal C U_r-f(r)^p U_r(x)^p.}\tag{2}
$$

In the last term all coefficients, including the parameters, are raised to the $p$-th power. This root is the unique series $R+O(X)$ over $\mathbb F_p(r,t)$ because the derivative after clearing $2K(X)$ is $t^p$ modulo $X$.

**Proof.** The adjoint of $-N/t$ for the pairing selecting the coefficient of the basis vector $1$ in the product is $D'-f(r-D')K/t$ with $D'=E+r-z$. Put $M=f(r)U_r$. As in Part XIII, right division gives

$$
(D'-f(r-D')K/t)\circ G=Q(D'-M).
$$

The remainder vanishes because the remainder of $(D')^i$ composed with multiplication by $H$ is $(E+M)^i H$ by the product rule. Substituting this in the left side gives $(E+M)G-f(r-E-M)U_r=0$. Since $\det G=G(x)^p$ is a unit, it suffices to make $D'-M$ singular. As in Part XIII, the characteristic-$p$ product rule and conjugation by $x$ give

$$
\det(D'-M)=(D'-M)^p-(D'-M)=R-Y+\mathcal C M-M^p .
$$

The middle expression is scalar. Taking $Y=y$ gives (2), by passing to an algebraic extension for $z$ if necessary.

## 2. Structural jets and a classification at seven

Set $t=1$. For $\alpha=0,-1$ write $b_0=2,b_{-1}=1$. For a function of $r$ put $[i]_\alpha H=[v^i]H(\alpha+v)$. Formula (2) gives

$$
\mathcal C U_\alpha=\tfrac12[b_\alpha]_\alpha(y-R)
=\frac{[b_\alpha-1]_\alpha\widetilde A-[b_\alpha]_\alpha B}{2A(\alpha)} .
\tag{3}
$$

Indeed $[b_\alpha]_\alpha f=2$ and $R=-v+v^p$. Inserting (2) into (1) through order $b_\alpha$ gives the second equality. For $\alpha=0$ the lower term gives $[1]_0 B=\widetilde A(0)$. Thus for any positive layer $s=\nu_p(f(m))$ with $m\equiv\alpha\bmod p$ the complete discrepancy series is recovered by applying $\mathcal C^{s-1}(\mathcal C-1)$ to (3). At an ordinary residue $r$ the discrepancy series is simply $y/f(r)$ after specialization, since $R=0$ and coefficients are then in the prime field.

At $p=7$ the full series of the natural layer vanishes exactly for

$$
7\mid m,\quad\text{or}\quad49\mid m+1,\quad\text{or}\quad m\equiv1\bmod7 .
$$

For ordinary residues this follows from the table $0,5,4,3,6$ for the first discrepancy and the identity for residue 1 in Part XIII. For the structural cases $\mathcal C^2 U_\alpha=\mathcal C^3 U_\alpha$ by the split fractions in [the first-digit proof, Section 5](../kernel/layers/README.md) and the change-of-coordinate rule in [the tangent computation](seven.md). The remaining case $\nu_7(m+1)=1$ has first discrepancy $U_{49}(-1)-U_7(-1)=0-6=1\bmod7$ by that recursion. In particular the $13+49k$ candidates give a nonzero first discrepancy, even though the $29+49k$ candidates give zero in every ordinary degree. A nonzero first discrepancy does not preclude a zero of the interpolation for its particular starting index.

## 3. The two ends of the deformation

For $r\in\mathbb F_p\setminus\{0,-1\}$ define the invariant of the winding cubic

$$
j^{\rm cyc}(X,t)=1728\,\frac{4 A^3}{4 A^3+27 B^2}.
$$

It has two useful expansions. Write $J_i=[x^i](x/W)^3$, $R_i(X)=\sum_{n\ge0}J_{i+np} X^n$ for $i=0,1,2$, $H=R_1^2-R_0R_2$. The coefficient at $t=0$ satisfies

$$
[t]j^{\rm cyc}(X,t)=5832\,\frac{H^2}{R_1^3}\frac{(r+1)^2}{r}. \tag{4}
$$

In fact $[t]A=-rR_1/2$ and $[t^2]B=-r(r+1)H/4$. In the trace of length one only the double pole at site 0 enters. In length two the stationary term contributes $-r(r+1)R_1^2/4$ after division by 2. The adjacent sites $-1,0$ in the two possible orders contribute $r(r+1)R_0R_2/4$ from the product of a simple and a double pole. No other pair has pole order three. The corrections at $p+1,p+2$ for these degrees are absent. This proves (4). At $X=0$, $R_1=3,H=33$, yielding exactly the coefficient $235224(r+1)^2/r$ of the [characteristic-zero cubic](../zetabridge/cubic.md) after reduction. At $p=11$, $H=8X+O(X^2)$, so the positive windings still give a nonzero series.

At $t=1$, let $k$ be the first index with $\delta_k\ne0$ in the ordinary discrepancy series. Then

$$
j^{\rm cyc}(X,1)-1728
=-23328 f(r)^2\delta_k^2 X^{2k+1}+O(X^{2k+2}). \tag{5}
$$

Indeed (2) gives $y=f(r)\delta_k X^k+\cdots$ and $B=-y^3-Ay$ with $A=(2X)^{-1}+O(1)$. If all discrepancies vanish then $j^{\rm cyc}(X,1)=1728$ identically, and conversely. This is a cubic on the $X$-line. The contact order in (5) concerns a different variable and specialization from (4).

Thus each ordinary row requiring the first $n$ differences to vanish in [the simultaneous shift test](../zetabridge/logarithms.md) requires contact of order at least $2n+3$ at $1728$. For $p\ne11$ the common factor $(r+1)^2/r$ in (4) is nonzero at all these ordinary rows. This does not bound the contact order in (5). In particular at $p=7,r=1$, (4) is a unit at $X=0$ while the contact in (5) is infinite.
